#!/usr/bin/env python3
"""Analysis utilities for glass_heat output: OZ fits of S4(q), g4(r), chord lengths, Avrami, fictive temp."""
import csv, math, os, glob
import numpy as np
from scipy.optimize import curve_fit


def read_csv_comment(path):
    meta = {}
    rows = []
    with open(path) as f:
        lines = f.readlines()
    data_lines = []
    for ln in lines:
        if ln.startswith("#"):
            for tok in ln[1:].strip().split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    try:
                        meta[k] = float(v)
                    except ValueError:
                        meta[k] = v
        else:
            data_lines.append(ln)
    if data_lines:
        rows = list(csv.DictReader(data_lines))
    return meta, rows


def cross_time(ts, ys, target):
    for i in range(1, len(ys)):
        y0, y1 = ys[i - 1], ys[i]
        if (y0 >= target and y1 <= target) or (y0 <= target and y1 >= target):
            dy = y1 - y0
            if dy == 0:
                return ts[i]
            return ts[i - 1] + (ts[i] - ts[i - 1]) * (target - y0) / dy
    return float("nan")


def reconstruct_nvec(q_min_shell0):
    """Reconstruct exact shell wavevector counts nvec(q) from glass_heat.cpp's periodic binning.

    Shell 0 is (0, 1.5*dq], containing the 4 upper-half-plane wavevectors {(1,0),(0,1),(1,1),(-1,1)}
    whose mean magnitude is q_min_shell0 = ((2 + 2*sqrt(2))/4) * dq.
    """
    dq = q_min_shell0 / ((2.0 + 2.0 * math.sqrt(2.0)) / 4.0)
    L0 = 2.0 * math.pi / dq
    nmax = min(22, max(8, int(math.floor(2.2 * L0 / (2.0 * math.pi)))))
    q_edges = [(m + 0.5) * dq for m in range(1, 17)]
    q_cur = 16.5 * dq
    while q_cur < 2.2:
        q_cur *= 1.15
        q_edges.append(q_cur)
    nbins = len(q_edges)
    cnt = [0] * nbins
    qsum = [0.0] * nbins
    for mx in range(-nmax, nmax + 1):
        for my in range(0, nmax + 1):
            if my == 0 and mx <= 0:
                continue
            qmag = dq * math.hypot(mx, my)
            if qmag >= q_edges[-1]:
                continue
            m2 = mx * mx + my * my
            if m2 > 144 and ((abs(mx) + my) % 2 != 0):
                continue
            if m2 > 300 and ((abs(mx) % 2 != 0) or (my % 2 != 0)):
                continue
            b = next((i for i, e in enumerate(q_edges) if e >= qmag), nbins)
            if b < nbins:
                cnt[b] += 1
                qsum[b] += qmag
    qs_out = np.array([qsum[i] / cnt[i] for i in range(nbins) if cnt[i] > 0], dtype=float)
    nv_out = np.array([cnt[i] for i in range(nbins) if cnt[i] > 0], dtype=float)
    return qs_out, nv_out


def fit_s4(qs, s4, p=1.5, q_max=None, s4_inf=0.0, space="log", max_xi=500.0, nvec=None):
    """Fit S4(q) = s4_inf + chi4 / (1 + (q*xi)^2)^p in log or linear space.

    Parameters
    ----------
    p : float
        Exponent: p=1.0 for Ornstein-Zernike (OZ), p=1.5 for 2D sharp-interface Debye-Porod (DP).
    s4_inf : float
        High-q constant baseline (0.0 for unsubtracted, Var(b) for subtracted).
    space : {"log", "lin"}
        "log" fits log(model) to log(S4) on points with S4 > s4_inf;
        "lin" fits model to S4 in linear least squares on all points q <= q_max.
    nvec : array-like or None
        If provided, applies Gaussian mode-count weighting: sigma = 1/sqrt(nvec) in log space
        and sigma = S4/sqrt(nvec) in linear space.
    """
    qs = np.asarray(qs, dtype=float)
    s4 = np.asarray(s4, dtype=float)
    if space == "log":
        mask = np.isfinite(qs) & np.isfinite(s4) & (s4 > s4_inf)
    else:
        mask = np.isfinite(qs) & np.isfinite(s4)
    if q_max is not None:
        mask &= (qs <= q_max)
    qf, sf = qs[mask], s4[mask]
    if len(qf) < 3:
        return dict(chi4=float("nan"), xi4=float("nan"), xi4_se=float("nan"),
                    chi4_se=float("nan"), r2=float("nan"), npts=int(len(qf)),
                    capped=False, p=float(p), space=space, s4_inf=float(s4_inf))

    # Initial guess via linear regression on (S4 - s4_inf)^(-1/p) vs q^2 on positive excess points
    pos = sf > s4_inf
    if np.sum(pos) >= 2:
        inv_y = np.power(sf[pos] - s4_inf, -1.0 / p)
        A = np.vstack([np.ones(np.sum(pos)), qf[pos] ** 2]).T
        c0, c1 = np.linalg.lstsq(A, inv_y, rcond=None)[0]
        chi_init = max(c0, 1e-6) ** (-p)
        xi_init = math.sqrt(max(c1 / max(c0, 1e-6), 0.1))
    else:
        chi_init = max(float(sf[0] - s4_inf), 1.0)
        xi_init = 3.0

    def model(q, chi, xi):
        return s4_inf + chi / np.power(1.0 + (q * xi) ** 2, p)

    sigma = None
    if space == "log":
        fit_fn = lambda q, chi, xi: np.log(np.maximum(model(q, chi, xi), 1e-12))
        y_target = np.log(sf)
        if nvec is not None:
            nvf = np.asarray(nvec, dtype=float)[mask]
            sigma = 1.0 / np.sqrt(np.maximum(nvf, 1.0))
    elif space == "lin":
        fit_fn = model
        y_target = sf
        if nvec is not None:
            nvf = np.asarray(nvec, dtype=float)[mask]
            sigma = np.maximum(sf, 1e-6) / np.sqrt(np.maximum(nvf, 1.0))
    else:
        raise ValueError(f"Unknown fit space: {space}")

    try:
        popt, pcov = curve_fit(
            fit_fn, qf, y_target,
            p0=[max(min(chi_init, 1e5), 0.2), max(min(xi_init, 0.4 * max_xi), 0.2)],
            sigma=sigma,
            absolute_sigma=False,
            bounds=([1e-3, 0.05], [1e6, max_xi]),
            maxfev=50000,
        )
        chi, xi = float(popt[0]), float(popt[1])
        diag = np.diag(pcov)
        xi_se = float(np.sqrt(diag[1])) if (np.isfinite(diag[1]) and diag[1] > 0.0) else float("inf")
        chi_se = float(np.sqrt(diag[0])) if (np.isfinite(diag[0]) and diag[0] > 0.0) else float("inf")
        pred = fit_fn(qf, chi, xi)
        ss_res = float(np.sum((y_target - pred) ** 2))
        ss_tot = float(np.sum((y_target - np.mean(y_target)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
        capped = bool(
            xi >= 0.95 * max_xi
            or chi >= 0.95e6
            or (not math.isfinite(xi_se))
            or xi_se > 10.0 * xi
        )
        return dict(chi4=chi, xi4=xi, xi4_se=xi_se, chi4_se=chi_se,
                    r2=float(r2), npts=int(len(qf)),
                    capped=capped,
                    p=float(p), space=space, s4_inf=float(s4_inf))
    except Exception:
        return dict(chi4=float("nan"), xi4=float("nan"), xi4_se=float("nan"),
                    chi4_se=float("nan"), r2=float("nan"), npts=int(len(qf)),
                    capped=False, p=float(p), space=space, s4_inf=float(s4_inf))


def fit_oz(qs, s4, q_max=None, s4_inf=0.0, space="log", max_xi=500.0, nvec=None):
    """Fit Ornstein-Zernike S4(q) = s4_inf + chi4 / (1 + (q*xi)^2) (p=1)."""
    return fit_s4(qs, s4, p=1.0, q_max=q_max, s4_inf=s4_inf, space=space, max_xi=max_xi, nvec=nvec)


def fit_dp(qs, s4, q_max=1.5, s4_inf=0.0, space="log", max_xi=200.0, nvec=None):
    """Fit 2D Debye-Porod S4(q) = s4_inf + chi4 / (1 + (q*xi)^2)^1.5 (p=1.5)."""
    return fit_s4(qs, s4, p=1.5, q_max=q_max, s4_inf=s4_inf, space=space, max_xi=max_xi, nvec=nvec)


def fit_oz_free_p(qs, s4, q_max=None):
    """Also check generalized OZ S4(q) = chi4 / (1 + (q*xi)^2)^p (e.g. p=1.5 for sharp-interface 2D Porod)."""
    qs = np.asarray(qs, dtype=float)
    s4 = np.asarray(s4, dtype=float)
    mask = np.isfinite(qs) & np.isfinite(s4) & (s4 > 0)
    if q_max is not None:
        mask &= (qs <= q_max)
    qf, sf = qs[mask], s4[mask]
    if len(qf) < 4:
        return dict(chi4=float("nan"), xi4=float("nan"), p=float("nan"), r2=float("nan"))
    try:
        popt, _ = curve_fit(
            lambda q, chi, xi, p: np.log(chi / np.power(1.0 + (q * xi) ** 2, p)),
            qf, np.log(sf),
            p0=[max(sf[0], 1.0), 3.0, 1.0],
            bounds=([1e-3, 0.05, 0.3], [1e6, 500.0, 3.0]),
            maxfev=20000,
        )
        chi, xi, p = popt
        pred = np.log(chi / np.power(1.0 + (qf * xi) ** 2, p))
        ylog = np.log(sf)
        r2 = 1.0 - np.sum((ylog - pred) ** 2) / max(np.sum((ylog - np.mean(ylog)) ** 2), 1e-12)
        return dict(chi4=float(chi), xi4=float(xi), p=float(p), r2=float(r2))
    except Exception:
        return dict(chi4=float("nan"), xi4=float("nan"), p=float("nan"), r2=float("nan"))


def g4_lengths(rs, g4):
    """Model-free real-space correlation lengths from normalized g4(r) (g4(0)=1)."""
    rs = np.asarray(rs, dtype=float)
    g4 = np.asarray(g4, dtype=float)
    if len(rs) < 3:
        return dict(xi_int=float("nan"), xi_e=float("nan"), xi_r2=float("nan"), r_zero=float("nan"))
    # Integral correlation length in 2D: int_0^{r0} r g4(r) dr / int_0^{r0} g4(r) dr?
    # Better: sqrt( int_0^{r0} r^3 g4(r) dr / (2 int_0^{r0} r g4(r) dr) ) = second-moment length
    # Wait: for g4(r) = exp(-r/xi): int_0^inf r g4 dr = xi^2, int r^3 g4 dr = 6 xi^4 -> sqrt(6/2) xi = sqrt(3) xi
    # And integral length L_int = sqrt( 2 * int_0^{r0} r g4(r) dr ) gives sqrt(2) xi!
    # Also report exact 1/e decay distance r_e where g4(r_e) = 1/e!
    # Cut at first zero crossing (or first time g4 < 0.01) to avoid noise tail
    cut = len(rs)
    r_zero = float("nan")
    for i in range(len(rs)):
        if g4[i] <= 0.0:
            cut = i
            if i > 0:
                r_zero = rs[i - 1] + (rs[i] - rs[i - 1]) * (0.0 - g4[i - 1]) / (g4[i] - g4[i - 1])
            else:
                r_zero = rs[0]
            break
    xi_e = cross_time(list(rs), list(g4), 1.0 / math.e)
    dr = rs[1] - rs[0] if len(rs) > 1 else 0.5
    rc = rs[:cut]
    gc = g4[:cut]
    if len(rc) >= 2:
        I1 = float(np.trapezoid(rc * gc, rc))
        I3 = float(np.trapezoid((rc**3) * gc, rc))
        # Exact exponential check: if g4(r)=exp(-r/xi), I1 = xi^2, so sqrt(I1) = xi; I0 = int g4 dr = xi!
        I0 = float(np.trapezoid(gc, rc))
        xi_int = I0
        xi_r2 = math.sqrt(max(I3 / (6.0 * I1), 0.0)) if I1 > 0 else float("nan")
    else:
        xi_int = float("nan")
        xi_r2 = float("nan")
    return dict(xi_int=xi_int, xi_e=xi_e, xi_r2=xi_r2, r_zero=r_zero)


def avrami_exponent(ts, xls, xl_min=0.05, xl_max=0.95):
    """Compute local effective Avrami exponent n(xl) = d ln(-ln(1-xl)) / d ln(t) and window fit."""
    ts = np.asarray(ts, dtype=float)
    xls = np.asarray(xls, dtype=float)
    m = (xls > xl_min) & (xls < xl_max) & (ts > 0)
    if np.sum(m) < 4:
        return float("nan"), float("nan"), float("nan")
    x = np.log(ts[m])
    y = np.log(-np.log(1.0 - xls[m]))
    # Global linear fit over [xl_min, xl_max]
    slope, intercept = np.polyfit(x, y, 1)
    # Early [0.02, 0.25] and late [0.40, 0.90]
    def wfit(a, b):
        mm = (xls > a) & (xls < b) & (ts > 0)
        if np.sum(mm) < 3:
            return float("nan")
        return float(np.polyfit(np.log(ts[mm]), np.log(-np.log(1.0 - xls[mm])), 1)[0])
    return float(slope), wfit(0.02, 0.25), wfit(0.40, 0.90)


def fit_s4_file(path, q_max_list=(0.6, 1.0, 1.5, 2.2), col="S4_bin"):
    meta, rows = read_csv_comment(path)
    if not rows:
        return meta, {}
    qs = [float(r["q"]) for r in rows]
    s4 = [float(r[col]) for r in rows]
    out = {}
    for qm in q_max_list:
        out[qm] = fit_oz(qs, s4, q_max=qm, s4_inf=0.0)
    out["free_p"] = fit_oz_free_p(qs, s4, q_max=1.8)
    # Peak wavevector
    idx_max = int(np.argmax(s4))
    out["q_peak"] = qs[idx_max]
    out["s4_peak"] = s4[idx_max]
    out["s4_qmin"] = s4[0]
    out["q_min"] = qs[0]
    # Note: discrete q-ratio estimator xi_q12 = sqrt((S4(q1)/S4(q2) - 1) / (q2^2 - q1^2))
    # Only valid if S4(q1) > S4(q2) > 0
    if len(qs) >= 2 and s4[0] > s4[1] > 0:
        out["xi_q12"] = math.sqrt((s4[0] / s4[1] - 1.0) / max(qs[1] ** 2 - qs[0] ** 2, 1e-12))
    else:
        out["xi_q12"] = float("nan")
    return meta, out


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "phase0":
        p0 = ".tmp/PC-016136/phase0"
        print(f"{'T':>6} {'tau_B':>7} {'tau_xl':>7} {'xi4_OZ':>7} {'chi4_OZ':>8} {'p_gen':>6} {'xi4_p':>7} {'xi_cb':>7} {'xi_cr':>7} {'xi_int':>7} {'xi_e':>6} {'l_liq':>6} {'l_gla':>6}")
        for f in sorted(glob.glob(f"{p0}/eq_N4096_T*_eq_trace.csv")):
            T = float(os.path.basename(f).split("_T")[1].split("_eq")[0])
            rows = list(csv.DictReader(open(f)))
            ts = [float(r["t"]) for r in rows]
            tb = cross_time(ts, [float(r["CB"]) for r in rows], 0.5)
            tx = cross_time(ts, [float(r["xl"]) for r in rows], 0.5)
            # Find s4 closest to xl=0.50
            pfx = f.replace("_eq_trace.csv", "")
            s4fs = sorted(glob.glob(f"{pfx}_s4_xl*.csv"))
            best = min(s4fs, key=lambda p: abs(float(p.split("_xl")[1].replace(".csv", "")) - 0.50)) if s4fs else None
            if not best:
                continue
            meta, res_b = fit_s4_file(best, q_max_list=(1.2,), col="S4_bin")
            _, res_c = fit_s4_file(best, q_max_list=(1.2,), col="S4_cb")
            _, res_r = fit_s4_file(best, q_max_list=(1.2,), col="S4_cr")
            g4f = best.replace("_s4_", "_g4_")
            _, grows = read_csv_comment(g4f)
            gl = g4_lengths([float(r["r"]) for r in grows], [float(r["g4_bin_norm"]) for r in grows])
            df = f"{pfx}_diag.csv"
            drows = list(csv.DictReader(open(df)))
            drow = min(drows, key=lambda r: abs(float(r["xl"]) - 0.50)) if drows else {}
            print(f"{T:6.3f} {tb:7.2f} {tx:7.2f} {res_b[1.2]['xi4']:7.2f} {res_b[1.2]['chi4']:8.2f} "
                  f"{res_b['free_p']['p']:6.2f} {res_b['free_p']['xi4']:7.2f} "
                  f"{res_c[1.2]['xi4']:7.2f} {res_r[1.2]['xi4']:7.2f} "
                  f"{gl['xi_int']:7.2f} {gl['xi_e']:6.2f} "
                  f"{float(drow.get('l_liq', 'nan')):6.2f} {float(drow.get('l_gla', 'nan')):6.2f}")
