#!/usr/bin/env python3
"""PC-009294. Refit from the supplied point table or summarize raw MC runs.

The excluded density is removed at both entry points, before any pooling,
fitting or resampling. No run at phi = 0.638 enters this revision.
"""
import argparse, glob, json, os
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit, brentq
from scipy.interpolate import PchipInterpolator


DEFAULT_PREFIX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "summary")
EXCLUDED_PHI = 0.638


def retained_points(frame):
    """Apply the same cut to a CSV of group means as to raw metadata."""
    keep = ~np.isclose(frame["phi"].to_numpy(), EXCLUDED_PHI, rtol=0, atol=5e-6)
    return frame.loc[keep].copy()


def kww(t, tau, beta):
    return np.exp(-np.power(np.maximum(t, 1e-30) / tau, beta))


def fit_tau_kww(lag, fs):
    """Fit exp(-(t/tau)^beta) and interpolate the first 1/e crossing in log time."""
    m = np.isfinite(fs) & np.isfinite(lag) & (lag > 0)
    t = lag[m].astype(float)
    y = fs[m].astype(float)
    if len(t) < 5 or y[0] < 0.5 or np.nanmin(y) > 0.42:
        return np.nan, np.nan, np.nan, np.nan
    tau_1e = np.nan
    target = np.exp(-1.0)
    for i in range(len(y) - 1):
        if y[i] >= target and y[i + 1] <= target and y[i] != y[i + 1]:
            f = (y[i] - target) / (y[i] - y[i + 1])
            tau_1e = float(np.exp(np.log(t[i]) + f * (np.log(t[i + 1]) - np.log(t[i]))))
            break
    sel = (y <= 0.96) & (y >= 0.02)
    if sel.sum() < 4:
        sel = (y <= 0.99) & (y >= 0.01)
    if sel.sum() < 4:
        return np.nan, np.nan, tau_1e, np.nan
    p0_tau = tau_1e if np.isfinite(tau_1e) else float(t[-1])
    try:
        popt, _ = curve_fit(
            kww, t[sel], y[sel], p0=[p0_tau, 0.6],
            bounds=([1e-1, 0.15], [1e10, 2.0]), maxfev=12000
        )
        pred = kww(t[sel], *popt)
        ss_res = np.sum((y[sel] - pred) ** 2)
        ss_tot = np.sum((y[sel] - np.mean(y[sel])) ** 2) + 1e-30
        return float(popt[0]), float(popt[1]), tau_1e, float(1.0 - ss_res / ss_tot)
    except Exception:
        return np.nan, np.nan, tau_1e, np.nan


def interp_crossing_and_slope(x, logtau, target_logtau):
    """Find x_g where log10(tau)=target_logtau strictly inside bracketed data; return PCHIP/quad/lin slopes."""
    x, logtau = np.asarray(x, float), np.asarray(logtau, float)
    m = np.isfinite(x) & np.isfinite(logtau)
    x = np.asarray(x[m], float)
    y = np.asarray(logtau[m], float)
    idx = np.argsort(x)
    x, y = x[idx], y[idx]
    ux, inv = np.unique(x, return_inverse=True)
    uy = np.array([y[inv == i].mean() for i in range(len(ux))])
    if len(ux) < 3 or uy.min() > target_logtau or uy.max() < target_logtau:
        return None
    pchip = PchipInterpolator(ux, uy)
    xg_p = None
    for i in range(len(ux) - 1):
        if (uy[i] - target_logtau) * (uy[i + 1] - target_logtau) <= 0 and uy[i] != uy[i + 1]:
            xg_p = float(brentq(lambda v: pchip(v) - target_logtau, ux[i], ux[i + 1]))
            break
    if xg_p is None:
        return None
    m_pchip = float(xg_p * float(pchip.derivative()(xg_p)))

    # Local quadratic in the nearest log-times (up to five finite points).
    dists = np.abs(uy - target_logtau)
    k = min(len(ux), 5)
    near = np.sort(np.argsort(dists)[:k])
    xg_q, m_quad, curv_q = np.nan, np.nan, np.nan
    if len(near) >= 3:
        xspan = float(ux[near].max() - ux[near].min())
        xs = (ux[near] - xg_p) / max(xspan, 1e-12)
        coef = np.polyfit(xs, uy[near], 2)
        c2, c1, c0 = coef[0], coef[1], coef[2] - target_logtau
        roots = np.roots([c2, c1, c0])
        real_r = [float(r.real) for r in roots if abs(r.imag) < 1e-8 and abs(r.real) < 1.0]
        if real_r:
            ds = min(real_r, key=lambda r: abs(r))
            root = xg_p + ds * xspan
            if ux[near[0]] <= root <= ux[near[-1]]:
                xg_q = root
                dydx_q = (2.0 * c2 * ds + c1) / xspan
                m_quad = float(xg_q * dydx_q)
                curv_q = float(2.0 * c2 * xg_q * xg_q / (xspan * xspan))

    # Local linear fit on the bracketing pair.
    br_i = None
    for i in range(len(ux) - 1):
        if uy[i] <= target_logtau <= uy[i + 1] and uy[i] != uy[i + 1]:
            br_i = i
            break
    if br_i is not None:
        slope_l = (uy[br_i + 1] - uy[br_i]) / (ux[br_i + 1] - ux[br_i])
        xg_l = ux[br_i] + (target_logtau - uy[br_i]) / slope_l
        m_lin = float(xg_l * slope_l)
    else:
        xg_l, m_lin = np.nan, np.nan

    return {
        "xg_pchip": xg_p, "m_pchip": m_pchip,
        "xg_quad": xg_q, "m_quad": m_quad, "curv_quad": curv_q,
        "xg_lin": xg_l, "m_lin": m_lin,
        "bracket_lo": ux[br_i] if br_i is not None else np.nan,
        "bracket_hi": ux[br_i+1] if br_i is not None else np.nan,
        "anchors": ux[near],
    }


def bootstrap_fits(x, samples, target):
    """Fit the same local quadratic to many curves on one fixed grid.

    Recompute the nearest five and the first bracket in every draw. The cubic
    interpolation and quadratic solve are vectorized over bootstrap replicates.
    Identical (possibly missing) columns must be used across draws. Return NaN
    for a missing bracket or a quadratic root outside the local x range.
    """
    x = np.asarray(x, float)
    y = np.asarray(samples, float)
    count = len(y)
    out = {k: np.full(count, np.nan) for k in
           ("xg_pchip", "m_pchip", "m_lin", "xg_quad", "m_quad")}
    if not count:
        return out
    valid = np.isfinite(x) & np.all(np.isfinite(y), axis=0)
    order = np.flatnonzero(valid)[np.argsort(x[valid])]
    x, y = x[order], y[:, order]
    if len(x) < 3:
        return out
    if np.any(np.diff(x) == 0):
        # As in the scalar estimator, average duplicate abscissas.
        ux = np.unique(x)
        y = np.column_stack([y[:, x == v].mean(axis=1) for v in ux])
        x = ux
        if len(x) < 3:
            return out
    crossed = ((y[:, :-1] - target) * (y[:, 1:] - target) <= 0) & (np.diff(y) != 0)
    take = np.flatnonzero(crossed.any(axis=1))
    if not len(take):
        return out
    y = y[take]
    left = np.argmax(crossed[take], axis=1)
    rows = np.arange(len(take))

    # The PCHIP pieces are monotone on bracketing intervals. Bisect within
    # each piece rather than constructing a separate root solver per curve.
    c = PchipInterpolator(x, y, axis=1).c[:, left, rows]
    lo, hi = np.zeros(len(take)), x[left + 1] - x[left]
    up = y[rows, left + 1] > y[rows, left]
    for _ in range(44):
        t = (lo + hi) / 2
        value = ((c[0] * t + c[1]) * t + c[2]) * t + c[3]
        lower = (value < target) == up
        lo, hi = np.where(lower, t, lo), np.where(lower, hi, t)
    center = x[left] + (lo + hi) / 2
    out["xg_pchip"][take] = center
    t = center - x[left]
    out["m_pchip"][take] = center * ((3*c[0]*t + 2*c[1])*t + c[2])
    # A noisy point can move across the reference. Re-select the bracket
    # rather than keeping the two adjacent densities fixed.
    secant = (y[rows, left+1] - y[rows, left]) / (x[left+1] - x[left])
    out["m_lin"][take] = x[left]*secant + target - y[rows, left]

    near = np.sort(np.argsort(np.abs(y - target), axis=1)[:, :5], axis=1)
    anchors = x[near]
    span = anchors[:, -1] - anchors[:, 0]
    u = (anchors - center[:, None]) / span[:, None]
    design = np.stack((u**2, u, np.ones_like(u)), axis=2)
    rhs = np.take_along_axis(y, near, axis=1) - target
    a, b, d = np.einsum("ijk,ik->ij", np.linalg.pinv(design), rhs).T
    # Stable root with smaller absolute value in the centered coordinate.
    disc = b*b - 4*a*d
    with np.errstate(invalid="ignore", divide="ignore"):
        step = -2*d / (b + np.copysign(np.sqrt(disc), b))
    root = center + step * span
    inside = (root >= anchors[:, 0]) & (root <= anchors[:, -1])
    out["xg_quad"][take[inside]] = root[inside]
    out["m_quad"][take[inside]] = (root * (2*a*step + b) / span)[inside]
    return out


def standard_error(values):
    """Population SD across usable parametric draws, as in the posted fit."""
    finite = values[np.isfinite(values)]
    return float(finite.std()) if len(finite) > 15 else np.nan



def fit_dynamic_models(x, logtau, label="phi"):
    """Fit Arrhenius/exponential (in Z or phi), VFT, parabolic, and MCT power-law."""
    m = np.isfinite(x) & np.isfinite(logtau)
    x, y = np.asarray(x[m], float), np.asarray(logtau[m], float)
    out = {}
    if len(x) < 5:
        return out
    # Linear (Arrhenius analogue in Z, exponential in phi)
    cl = np.polyfit(x, y, 1)
    out["lin_rmse"] = float(np.sqrt(np.mean((y - np.polyval(cl, x)) ** 2)))
    # Quadratic (parabolic / Bässler-like)
    cq = np.polyfit(x, y, 2)
    out["quad_rmse"] = float(np.sqrt(np.mean((y - np.polyval(cq, x)) ** 2)))
    out["quad_c2"] = float(cq[0])
    # VFT: y = A + B / (xc - x)
    xmax = float(x.max())
    try:
        hi = 0.90 if label == "phi" else 200.0
        p0_xc = xmax + (0.06 if label == "phi" else 15.0)
        p0_B = 0.3 if label == "phi" else 40.0
        popt, _ = curve_fit(
            lambda v, A, B, xc: A + B / np.maximum(xc - v, 1e-6),
            x, y, p0=[0.5, p0_B, p0_xc],
            bounds=([-5.0, 0.01, xmax + 1e-3], [5.0, 5000.0, hi]), maxfev=30000
        )
        pred = popt[0] + popt[1] / (popt[2] - x)
        out["vft_rmse"] = float(np.sqrt(np.mean((y - pred) ** 2)))
        out["vft_xc"] = float(popt[2])
        out["vft_A"] = float(popt[0])
        out["vft_B"] = float(popt[1])
    except Exception:
        pass
    # MCT power-law: y = A - gamma * log10(xc - x)
    try:
        hi = 0.85 if label == "phi" else 150.0
        p0_xc = xmax + (0.025 if label == "phi" else 6.0)
        popt, _ = curve_fit(
            lambda v, A, g, xc: A - g * np.log10(np.maximum(xc - v, 1e-6)),
            x, y, p0=[1.0, 2.5, p0_xc],
            bounds=([-10.0, 0.3, xmax + 1e-3], [15.0, 12.0, hi]), maxfev=30000
        )
        pred = popt[0] - popt[1] * np.log10(popt[2] - x)
        out["mct_rmse"] = float(np.sqrt(np.mean((y - pred) ** 2)))
        out["mct_xc"] = float(popt[2])
        out["mct_A"] = float(popt[0])
        out["mct_gamma"] = float(popt[1])
    except Exception:
        pass
    return out


def compute_z_exp(struct_path, nbins=10):
    """Exponential extrapolation log(g_eff(x)) = a + b*x on x in [0, 0.02]."""
    if not os.path.exists(struct_path):
        return np.nan
    df = pd.read_csv(struct_path)
    g = df[df["type"] == "gap"].head(nbins)
    x = g["x"].values
    y = g["val"].values
    m = y > 0
    if m.sum() < 4:
        return np.nan
    c = np.polyfit(x[m], np.log(y[m]), 1)
    return float(1.0 + np.exp(c[1]))


def load_runs(data_dir):
    metas = sorted(glob.glob(os.path.join(data_dir, "*_meta.json")))
    groups = defaultdict(list)
    for mp in metas:
        prefix = mp[:-len("_meta.json")]
        dp = prefix + "_dyn.csv"
        sp = prefix + "_struct.csv"
        if not os.path.exists(dp):
            continue
        with open(mp) as f:
            meta = json.load(f)
        # Do not let a legacy directory silently reinstate any of the seven runs.
        if abs(float(meta["phi"]) - EXCLUDED_PHI) <= 5e-6:
            continue
        dyn = pd.read_csv(dp)
        dl_ratio = float(meta["dl_planar"]) / max(float(meta["dl_free"]), 1e-12)
        mmsd = 1 if (float(meta["f_P"]) > 0 and dl_ratio > 1.1) else 0
        key = (
            int(meta["N"]),
            meta.get("dist", "power3"),
            round(float(meta.get("p_swap", 0.2)), 4),
            round(float(meta["f_R"]), 4),
            round(float(meta["f_P"]), 4),
            mmsd,
            round(float(meta["phi"]), 5),
        )
        groups[key].append((meta, dyn, sp, prefix))
    return groups


def summarize_groups(groups, n_boot=300, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for key, runs in sorted(groups.items()):
        N, dist, psw, fR, fP, mmsd, phi = key
        if abs(phi - EXCLUDED_PHI) <= 5e-6:
            continue
        # Use the union of observed lags for runs of different lengths.
        all_lags = sorted(set().union(*[set(d["lag"].values) for _, d, _, _ in runs]))
        lags = np.array(all_lags, float)
        if len(lags) < 5:
            continue

        def stack_col(col):
            return np.array([d.set_index("lag")[col].reindex(lags).values for _, d, _, _ in runs], float)

        def safe_nanmean(arr):
            count = np.sum(np.isfinite(arr), axis=0)
            return np.divide(np.nansum(arr, axis=0), count,
                             out=np.full(arr.shape[1], np.nan), where=count > 0)

        # Weight each lag by sample counts across runs
        cnt_m = np.nan_to_num(stack_col("cnt"), nan=0.0)
        tot_cnt = cnt_m.sum(axis=0)
        def wmean(col):
            vals = np.nan_to_num(stack_col(col), nan=0.0)
            with np.errstate(all="ignore"):
                return np.where(tot_cnt > 0, (vals * cnt_m).sum(axis=0) / np.maximum(tot_cnt, 1e-12), np.nan)

        fs1_avg = wmean("fs1_all")
        fs2_avg = wmean("fs2_all")
        fs1f_avg = wmean("fs1_free")
        fs1p_avg = wmean("fs1_pl")
        msd_avg = wmean("msd_all")
        chi4_m = stack_col("chi4")
        a2_m = stack_col("alpha2")
        h1_m = stack_col("fs1_h1")
        h2_m = stack_col("fs1_h2")
        chi4_avg = safe_nanmean(chi4_m)
        a2_avg = safe_nanmean(a2_m)
        h1_avg = safe_nanmean(h1_m)
        h2_avg = safe_nanmean(h2_m)

        # Use every sampled lag, subject to the decay requirement in fit_tau_kww.
        tau1, b1, t1e1, r21 = fit_tau_kww(lags, fs1_avg)
        tau2, b2, t1e2, r22 = fit_tau_kww(lags, fs2_avg)
        tau_f, bf, _, _ = fit_tau_kww(lags, fs1f_avg) if fP < 1.0 else (np.nan,)*4
        tau_p, bp, _, _ = fit_tau_kww(lags, fs1p_avg) if fP > 0.0 else (np.nan,)*4
        tau_h1, _, _, _ = fit_tau_kww(lags, h1_avg)
        tau_h2, _, _, _ = fit_tau_kww(lags, h2_avg)

        # Use longest runs for bootstrap if mixed pilot+prod
        max_prod = max(m["prod_sweeps"] for m, _, _, _ in runs)
        fs1_m = stack_col("fs1_all")
        long_idx = [i for i, (m, _, _, _) in enumerate(runs) if m["prod_sweeps"] >= 0.5 * max_prod]
        # The archived run bootstrap averaged the resampled curves per lag.
        b_pool = long_idx if len(long_idx) >= 2 else list(range(len(runs)))
        logtau1_se = np.nan
        if len(b_pool) >= 2 and np.isfinite(tau1):
            bt = []
            for _ in range(n_boot):
                idx = rng.choice(b_pool, size=len(b_pool), replace=True)
                y_b = safe_nanmean(fs1_m[idx])
                t_b, _, _, _ = fit_tau_kww(lags, y_b)
                if np.isfinite(t_b):
                    bt.append(np.log10(t_b))
            if len(bt) >= 15:
                logtau1_se = float(np.std(bt))
        # Also collect per-long-run individual tau1 values for dispersion check
        indiv_logtau = []
        for i in b_pool:
            ti, _, _, _ = fit_tau_kww(lags, fs1_m[i])
            if np.isfinite(ti):
                indiv_logtau.append(np.log10(ti))
        if (not np.isfinite(logtau1_se)) and len(indiv_logtau) >= 2:
            logtau1_se = float(np.std(indiv_logtau, ddof=1) / np.sqrt(len(indiv_logtau)))

        # Short-time diffusive proxy tau_0 = 6 / (k1_eff^2 * MSD(lag=1))
        k1_eff_mean = float(np.mean([m["k1_eff"] for m, _, _, _ in runs]))
        msd_lag1 = float(msd_avg[lags == 1.0][0]) if np.any(lags == 1.0) else np.nan
        tau0 = (6.0 / (k1_eff_mean ** 2 * msd_lag1)) if (np.isfinite(msd_lag1) and msd_lag1 > 0) else np.nan

        # Z is an unweighted mean over runs. Z_se refers only to Z_lin.
        Z_lin = float(np.mean([m["Z_lin"] for m, _, _, _ in runs]))
        Z_quad = float(np.mean([m["Z_quad"] for m, _, _, _ in runs]))
        Z_exp_vals = [compute_z_exp(sp) for _, _, sp, _ in runs]
        Z_exp = float(np.nanmean(Z_exp_vals)) if np.any(np.isfinite(Z_exp_vals)) else np.nan
        Z_bmcsl = float(np.mean([m["Z_BMCSL"] for m, _, _, _ in runs]))
        n_r = len(runs)
        Z_se = float(np.std([m["Z_lin"] for m, _, _, _ in runs], ddof=1) / np.sqrt(n_r)) if n_r > 1 else np.nan
        # Minimum observed pooled fs1 for the decay check
        fs1_min = float(np.nanmin(fs1_avg))
        # Longest observed lag
        end_lag = float(np.max(lags[np.isfinite(fs1_avg)]))

        rows.append({
            "N": N, "dist": dist, "p_swap": psw, "f_R": fR, "f_P": fP, "mmsd": mmsd, "phi": phi,
            "n_runs": n_r, "n_long": len(b_pool), "max_prod": max_prod,
            "eq_max": int(max(m["eq_sweeps"] for m, _, _, _ in runs)),
            "end_lag": end_lag, "fs1_min": fs1_min,
            "tau1": tau1, "log10_tau1": np.log10(tau1) if np.isfinite(tau1) else np.nan,
            "log10_tau1_se": logtau1_se, "beta1": b1, "tau1_1e": t1e1,
            "log10_tau1_1e": np.log10(t1e1) if np.isfinite(t1e1) else np.nan,
            "r2_kww1": r21,
            "tau2": tau2, "log10_tau2": np.log10(tau2) if np.isfinite(tau2) else np.nan, "beta2": b2,
            "tau0": tau0, "log10_tau0": np.log10(tau0) if np.isfinite(tau0) else np.nan,
            "log10_tau1_rel": np.log10(tau1 / tau0) if (np.isfinite(tau1) and np.isfinite(tau0) and tau0 > 0) else np.nan,
            "tau_free": tau_f, "log10_tau_free": np.log10(tau_f) if np.isfinite(tau_f) else np.nan, "beta_free": bf,
            "tau_planar": tau_p, "log10_tau_planar": np.log10(tau_p) if np.isfinite(tau_p) else np.nan, "beta_planar": bp,
            "planar_free_ratio": (tau_p / tau_f) if (np.isfinite(tau_p) and np.isfinite(tau_f) and tau_f > 0) else np.nan,
            "tau_h1": tau_h1, "tau_h2": tau_h2,
            "aging_ratio": (tau_h2 / tau_h1) if (np.isfinite(tau_h1) and np.isfinite(tau_h2) and tau_h1 > 0) else np.nan,
            "chi4_star": float(np.nanmax(chi4_avg)),
            "alpha2_star": float(np.nanmax(a2_avg)),
            "Z_lin": Z_lin, "Z_quad": Z_quad, "Z_exp": Z_exp, "Z_BMCSL": Z_bmcsl, "Z_se": Z_se,
            "dl_free": float(np.mean([m["dl_free"] for m, _, _, _ in runs])),
            "dl_planar": float(np.mean([m["dl_planar"] for m, _, _, _ in runs])),
            "acc_t": float(np.mean([m["acc_trans_total"] for m, _, _, _ in runs])),
            "acc_sw": float(np.mean([m["acc_swap_total"] for m, _, _, _ in runs])),
            "sk_peak_k": float(np.mean([m["sk_peak_k"] for m, _, _, _ in runs])),
            "sk_peak_v": float(np.mean([m["sk_peak_v"] for m, _, _, _ in runs])),
            "max_plane_err": float(np.max([m["max_plane_err"] for m, _, _, _ in runs])),
        })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    source = ap.add_mutually_exclusive_group()
    source.add_argument("data_dir", nargs="?", help="directory of raw MC files (optional)")
    source.add_argument("--points", metavar="CSV", help="state-point input (default: supplied filtered table)")
    ap.add_argument("--out", help="output prefix (default: data/summary, or RAW_DIR/summary for raw runs)")
    ap.add_argument("--targets", default="3.5,4.0,4.5,5.0,5.3,5.5,5.7,6.0")
    ap.add_argument("--rel-targets", default="1.0,1.3,1.6,1.9,2.1")
    ap.add_argument("--nboot", type=int, default=400)
    ap.add_argument("--verbose", action="store_true", help="print all data tables")
    args = ap.parse_args()
    if args.nboot < 0:
        ap.error("nboot must be nonnegative")
    if args.data_dir and os.path.isfile(args.data_dir):
        args.points, args.data_dir = args.data_dir, None
    if not args.out:
        args.out = os.path.join(args.data_dir, "summary") if args.data_dir else DEFAULT_PREFIX

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    point_input = args.points or DEFAULT_PREFIX + "_points.csv"
    point_output = args.out + "_points.csv"
    if args.data_dir:
        groups = load_runs(args.data_dir)
        if not groups:
            ap.error("no retained raw runs found")
        df = summarize_groups(groups, n_boot=args.nboot)
        df.to_csv(point_output, index=False)
    else:
        source_df = pd.read_csv(point_input, float_precision="round_trip")
        df = retained_points(source_df)
        if len(df) != len(source_df) or os.path.realpath(point_input) != os.path.realpath(point_output):
            df.to_csv(point_output, index=False)
    print(f"Loaded {len(df)} retained state-point groups ({int(df['n_runs'].sum())} total trajectories).")

    cols = ["N", "dist", "f_R", "f_P", "mmsd", "phi", "n_runs", "fs1_min", "log10_tau1", "log10_tau1_se", "log10_tau1_rel", "beta1", "planar_free_ratio", "aging_ratio", "chi4_star", "Z_exp", "Z_BMCSL"]
    pd.set_option("display.max_rows", 300)
    pd.set_option("display.width", 220)
    print(f"Usable k1 decays: {df.tau1.count()} groups, {df.loc[df.tau1.notna(), 'n_runs'].sum()} trajectories.")
    if args.verbose:
        print(df[cols].to_string(index=False))

    targets = [float(x) for x in args.targets.split(",")]
    rel_targets = [float(x) for x in args.rel_targets.split(",")]
    rng = np.random.default_rng(123)
    frag_rows = []
    rel_rows = []
    fit_rows = []

    for (N, dist, psw, fR, fP, mmsd), sub in df.groupby(["N", "dist", "p_swap", "f_R", "f_P", "mmsd"]):
        sub = sub.sort_values("phi")
        if len(sub) < 4:
            continue
        phi = sub["phi"].values
        lt1 = sub["log10_tau1"].values
        # Do not impute a sampling error where a fitted decay has no run SE.
        # Retain the full array length (including missing decays) for the RNG.
        lt1_se = sub["log10_tau1_se"].to_numpy()
        known_se = np.isfinite(lt1_se) & (lt1_se > 0)
        boot_count = args.nboot if np.all(~np.isfinite(lt1) | known_se) else 0
        lt1_se = np.where(known_se, lt1_se, 0.0)
        lt2 = sub["log10_tau2"].values
        lt1e = sub["log10_tau1_1e"].values
        lt_rel = sub["log10_tau1_rel"].values
        lt_free = sub["log10_tau_free"].values
        lt_pl = sub["log10_tau_planar"].values
        Z = np.where(np.isfinite(sub["Z_exp"].values), sub["Z_exp"].values, sub["Z_lin"].values)
        Zb = sub["Z_BMCSL"].values

        # Descriptive model fits on the full finite KWW window
        fm_phi = fit_dynamic_models(phi, lt1, "phi")
        fm_Z = fit_dynamic_models(Z, lt1, "Z")
        fm_phi_rel = fit_dynamic_models(phi, lt_rel, "phi")
        fit_rows.append({
            "N": N, "dist": dist, "f_R": fR, "f_P": fP, "mmsd": mmsd,
            "n_pts": int(np.isfinite(lt1).sum()),
            "log10_tau_max": sub["log10_tau1"].max(),
            "log10_rel_max": sub["log10_tau1_rel"].max(),
            "phi_min": float(phi[np.isfinite(lt1)].min()) if np.any(np.isfinite(lt1)) else np.nan,
            "phi_max": float(phi[np.isfinite(lt1)].max()) if np.any(np.isfinite(lt1)) else np.nan,
            **{f"phi_{k}": v for k, v in fm_phi.items()},
            **{f"Z_{k}": v for k, v in fm_Z.items()},
            **{f"rel_{k}": v for k, v in fm_phi_rel.items()},
        })

        for tstar in targets:
            rp = interp_crossing_and_slope(phi, lt1, tstar)
            if rp is None:
                continue
            rz = interp_crossing_and_slope(Z, lt1, tstar)
            rzb = interp_crossing_and_slope(Zb, lt1, tstar)
            rp2 = interp_crossing_and_slope(phi, lt2, tstar)
            rp1e = interp_crossing_and_slope(phi, lt1e, tstar)
            rz1e = interp_crossing_and_slope(Z, lt1e, tstar)
            rpf = interp_crossing_and_slope(phi, lt_free, tstar) if fP < 1.0 else None
            rpp = interp_crossing_and_slope(phi, lt_pl, tstar) if fP > 0.0 else None

            # Interleave KWW and 1/e draws as in the original scalar loop.
            # All time definitions use the archived KWW log-time SE as a proxy.
            noise = rng.normal(0.0, lt1_se, (boot_count, 2, len(phi)))
            lt_s, lt1e_s = lt1 + noise[:, 0], lt1e + noise[:, 1]
            bp = bootstrap_fits(phi, lt_s, tstar)
            bz = bootstrap_fits(Z, lt_s, tstar)
            bzb = bootstrap_fits(Zb, lt_s, tstar)
            bp1e = bootstrap_fits(phi, lt1e_s, tstar)
            bz1e = bootstrap_fits(Z, lt1e_s, tstar)

            # Interpolate beta1, chi4*, tau_rel at phi_g
            m_ok = np.isfinite(lt1)
            phi_ok = phi[m_ok]
            def interp_at(col):
                vals = sub[col].values[m_ok]
                mk = np.isfinite(vals)
                if mk.sum() < 2 or rp["xg_pchip"] < phi_ok[mk].min() or rp["xg_pchip"] > phi_ok[mk].max():
                    return np.nan
                return float(np.interp(rp["xg_pchip"], phi_ok[mk], vals[mk]))

            frag_rows.append({
                "N": N, "dist": dist, "p_swap": psw, "f_R": fR, "f_P": fP, "mmsd": mmsd,
                "log10_tau_star": tstar,
                "phi_g": rp["xg_pchip"], "phi_g_se": standard_error(bp["xg_pchip"]),
                "m_phi_pchip": rp["m_pchip"],
                "m_phi_quad": rp["m_quad"], "m_phi_se": standard_error(bp["m_quad"]),
                "m_phi_lin": rp["m_lin"],
                "curv_phi_quad": rp["curv_quad"],
                "m_phi_k2": rp2["m_quad"] if rp2 else np.nan,
                "m_phi_1e": rp1e["m_quad"] if rp1e else np.nan,
                "m_phi_1e_se": standard_error(bp1e["m_quad"]),
                "m_Z_1e": rz1e["m_quad"] if rz1e else np.nan,
                "m_Z_1e_se": standard_error(bz1e["m_quad"]),
                "m_phi_free": rpf["m_quad"] if rpf else np.nan,
                "m_phi_planar": rpp["m_quad"] if rpp else np.nan,
                "Z_g": rz["xg_pchip"] if rz else np.nan,
                "m_Z_pchip": rz["m_pchip"] if rz else np.nan,
                "m_Z_quad": rz["m_quad"] if rz else np.nan,
                "m_Z_se": standard_error(bz["m_quad"]),
                "m_Z_lin": rz["m_lin"] if rz else np.nan,
                "m_Zb_quad": rzb["m_quad"] if rzb else np.nan,
                "m_Zb_se": standard_error(bzb["m_quad"]),
                "curv_Z_quad": rz["curv_quad"] if rz else np.nan,
                "beta1_at_g": interp_at("beta1"),
                "chi4_at_g": interp_at("chi4_star"),
                "log10_rel_at_g": interp_at("log10_tau1_rel"),
                "phi_lo": rp["bracket_lo"], "phi_hi": rp["bracket_hi"],
                "fit_phi": " ".join(f"{v:g}" for v in rp["anchors"]),
                "phi_g_quad": rp["xg_quad"], "phi_g_quad_se": standard_error(bp["xg_quad"]),
                "Z_g_quad": rz["xg_quad"] if rz else np.nan,
                "Z_g_quad_se": standard_error(bz["xg_quad"]),
                "Zb_g_quad": rzb["xg_quad"] if rzb else np.nan,
                "m_phi_pchip_se": standard_error(bp["m_pchip"]),
                "m_Z_pchip_se": standard_error(bz["m_pchip"]),
                "m_phi_lin_se": standard_error(bp["m_lin"]),
                "m_Z_lin_se": standard_error(bz["m_lin"]),
                "nboot": boot_count,
                "n_bracket": int(np.isfinite(bp["xg_pchip"]).sum()),
                "n_phi": int(np.isfinite(bp["m_quad"]).sum()),
                "n_Z": int(np.isfinite(bz["m_quad"]).sum()),
                "n_Zb": int(np.isfinite(bzb["m_quad"]).sum()),
                "n_phi_1e": int(np.isfinite(bp1e["m_quad"]).sum()),
                "n_Z_1e": int(np.isfinite(bz1e["m_quad"]).sum()),
            })

        for rstar in rel_targets:
            rr = interp_crossing_and_slope(phi, lt_rel, rstar)
            if rr is None:
                continue
            rzr = interp_crossing_and_slope(Z, lt_rel, rstar)
            rzbr = interp_crossing_and_slope(Zb, lt_rel, rstar)
            lt_s = lt_rel + rng.normal(0.0, lt1_se, (boot_count, len(phi)))
            bp = bootstrap_fits(phi, lt_s, rstar)
            bz = bootstrap_fits(Z, lt_s, rstar)
            rel_rows.append({
                "N": N, "dist": dist, "f_R": fR, "f_P": fP, "mmsd": mmsd,
                "log10_rel_star": rstar,
                "phi_g_rel": rr["xg_pchip"],
                "m_phi_rel_pchip": rr["m_pchip"],
                "m_phi_rel_quad": rr["m_quad"],
                "m_phi_rel_se": standard_error(bp["m_quad"]),
                "Z_g_rel": rzr["xg_pchip"] if rzr else np.nan,
                "m_Z_rel_quad": rzr["m_quad"] if rzr else np.nan,
                "m_Z_rel_se": standard_error(bz["m_quad"]),
                "m_Zb_rel_quad": rzbr["m_quad"] if rzbr else np.nan,
                "phi_lo": rr["bracket_lo"], "phi_hi": rr["bracket_hi"],
                "fit_phi": " ".join(f"{v:g}" for v in rr["anchors"]),
                "phi_g_rel_quad": rr["xg_quad"],
                "Z_g_rel_quad": rzr["xg_quad"] if rzr else np.nan,
                "nboot": boot_count,
                "n_bracket": int(np.isfinite(bp["xg_pchip"]).sum()),
                "n_phi": int(np.isfinite(bp["m_quad"]).sum()),
                "n_Z": int(np.isfinite(bz["m_quad"]).sum()),
            })

    fdf = pd.DataFrame(frag_rows)
    rdf = pd.DataFrame(rel_rows)
    mdf = pd.DataFrame(fit_rows)
    fdf.to_csv(args.out + "_fragility.csv", index=False)
    rdf.to_csv(args.out + "_fragility_rel.csv", index=False)
    mdf.to_csv(args.out + "_models.csv", index=False)

    if not args.verbose:
        if len(fdf):
            shown = fdf.query("N == 512 and dist == 'power3' and f_R == 0 and mmsd == 0 and log10_tau_star == 5.5")
            print(shown[["f_P", "phi_g", "phi_g_quad", "m_phi_quad", "m_phi_se", "m_Z_quad", "m_Z_se", "m_Zb_quad", "n_phi", "n_Z"]].to_string(index=False))
        return

    print("\n=== RAW FRAGILITY (log10 tau_alpha = target) ===")
    if len(fdf):
        fcols = ["N", "dist", "f_R", "f_P", "mmsd", "log10_tau_star", "phi_g", "m_phi_pchip", "m_phi_quad", "m_phi_se", "m_phi_lin", "m_phi_k2", "m_phi_free", "m_phi_planar", "Z_g", "m_Z_quad", "m_Z_se", "m_Zb_quad", "beta1_at_g", "log10_rel_at_g", "chi4_at_g"]
        print(fdf[fcols].to_string(index=False))
    print("\n=== CLOCK-NORMALIZED FRAGILITY (log10 (tau_alpha / tau_0) = target) ===")
    if len(rdf):
        print(rdf.to_string(index=False))
    print("\n=== GLOBAL MODEL FITS ===")
    if len(mdf):
        mcols = ["N", "dist", "f_R", "f_P", "mmsd", "n_pts", "phi_lin_rmse", "phi_quad_rmse", "phi_vft_rmse", "phi_vft_xc", "phi_mct_rmse", "phi_mct_xc", "phi_mct_gamma", "Z_lin_rmse", "Z_quad_rmse", "Z_vft_rmse"]
        print(mdf[[c for c in mcols if c in mdf.columns]].to_string(index=False))


if __name__ == "__main__":
    main()
