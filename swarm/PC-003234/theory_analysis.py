#!/usr/bin/env python3
"""
Exact theoretical and numerical audit for PC-003234:
  1. Model-free vs parametric estimator bias: GG(alpha=2, beta), CD(beta),
     KWW(beta), and finite-window minimum log-derivative slope beta_min(Omega_max).
     Verified against analytic closed forms (Debye, KWW beta=0.5 via Faddeeva wofz,
     and high-frequency GG asymptotics).
  2. Modulus vs retardation-compliance mapping (G'' vs J''_ret vs epsilon'' vs M'')
     and BEL fluidity model comparison.
  3. Exact two-component self + cross-correlation superposition theorem:
     chi''(w) = (1-f) chi''_self(w; w_s) + f chi''_cross(w; w_c),
     with equal-area Kirkwood weight f = (g_K - 1)/g_K (and antiparallel g_K < 1),
     mapping (g_K, r = w_c/w_s) -> (beta_min, w_1/2, peak shift, RMSE vs GG(2,0.5),
     bimodality / Debye-shoulder boundary).

Outputs: submission/PC-003234/results/theory_audit.json
         submission/PC-003234/results/estimator_table.csv
         submission/PC-003234/results/self_cross_phase.csv
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import csv
import json
from pathlib import Path
import numpy as np
from scipy import integrate, optimize, special

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Susceptibility model functions (normalized area = 1 unless peak-normalized)
# ---------------------------------------------------------------------------

def debye_chi_pp(w):
    """Exact Debye susceptibility: integral d(ln w) = pi/2."""
    w = np.asarray(w, dtype=float)
    return w / (1.0 + w * w)


def cd_chi_star(w, beta):
    """Cole-Davidson complex susceptibility (1 + i w)^(-beta)."""
    w = np.asarray(w, dtype=float)
    return (1.0 + 1j * w) ** (-beta)


def cd_chi_pp(w, beta):
    """Cole-Davidson loss Im[-(1+iw)^(-beta)] = sin(beta atan w)/(1+w^2)^(beta/2)."""
    w = np.asarray(w, dtype=float)
    return np.sin(beta * np.arctan(w)) / np.power(1.0 + w * w, 0.5 * beta)


def hn_chi_pp(w, alpha, gamma):
    """Havriliak-Negami loss Im[-(1+(iw)^alpha)^(-gamma)] (>0)."""
    w = np.asarray(w, dtype=float)
    z = 1.0 + np.power(1j * w, alpha)
    return -np.imag(np.power(z, -gamma))


def gg_norm(alpha, beta):
    """Normalization N_GG so int G_GG(ln tau) d(ln tau) = 1."""
    r = beta / alpha
    return alpha * (r ** r) / special.gamma(r)


def gg_log_dist(u, alpha, beta):
    """G_GG(u) for u = ln(tau/tau0): N * exp(beta*u - (beta/alpha)*exp(alpha*u))."""
    r = beta / alpha
    # Clip exponent argument to avoid overflow in exp(alpha*u)
    eu = np.exp(np.clip(alpha * u, -700.0, 700.0))
    log_g = np.log(alpha) + r * np.log(r) - special.gammaln(r) + beta * u - r * eu
    return np.exp(np.clip(log_g, -745.0, 700.0))


def gg_chi_pp(w, alpha, beta, u_min=-35.0, u_max=8.0, n_pts=4000):
    """
    Susceptibility loss from Generalized Gamma distribution G_GG(ln tau):
        chi''(w) = int G_GG(ln tau) * (w*tau) / (1 + (w*tau)^2) d(ln tau).
    For alpha=2, beta=0.5, G decays doubly exponentially for u>0 and as e^(0.5 u) for u<0.
    For high w where the Debye kernel peaks near u = -ln(w), dynamically extend u_min.
    """
    w = np.atleast_1d(np.asarray(w, dtype=float))
    logw = np.log(w)
    # Adaptive lower bound so kernel peak is always >= 20 decades above u_min
    lo = min(u_min, float(np.min(-logw)) - 30.0 / max(beta, 0.15))
    hi = max(u_max, float(np.max(-logw)) + 20.0)
    # Make sure hi does not waste points where exp(alpha*u) >> 100
    hi_eff = min(hi, np.log(80.0 * alpha / beta) / alpha + 0.5)
    # Use a dense uniform grid in u covering both the G peak and kernel peak
    du_target = 0.015
    n = max(n_pts, int(np.ceil((hi_eff - lo) / du_target)))
    n = min(n, 25000)
    u = np.linspace(lo, hi_eff, n)
    g = gg_log_dist(u, alpha, beta)
    # Trapezoid weights
    du = u[1] - u[0]
    wt = np.full(n, du)
    wt[0] *= 0.5
    wt[-1] *= 0.5
    gw = g * wt
    # Compute in chunks to keep memory tiny
    out = np.empty_like(w)
    chunk = 128
    for i in range(0, len(w), chunk):
        lw = logw[i:i + chunk, None]
        x = np.exp(np.clip(lw + u[None, :], -700.0, 700.0))
        # Stable w*tau / (1 + (w*tau)^2) = 0.5 / cosh(ln(w*tau))
        ker = 0.5 / np.cosh(np.clip(lw + u[None, :], -700.0, 700.0))
        out[i:i + chunk] = ker @ gw
    return out


def gg_chi_pp_quad(w, alpha, beta):
    """Reference adaptive quadrature for verifying gg_chi_pp grid accuracy."""
    def integrand(u):
        return float(gg_log_dist(u, alpha, beta)) * (0.5 / np.cosh(np.log(w) + u))
    lo = min(-35.0, -np.log(w) - 45.0 / max(beta, 0.15))
    hi = np.log(120.0 * alpha / beta) / alpha
    pts = [-np.log(w), 0.0]
    pts = sorted(p for p in pts if lo < p < hi)
    val, err = integrate.quad(integrand, lo, hi, points=pts, epsabs=1e-13, epsrel=1e-11, limit=300)
    return val, err


def kww_chi_pp_half_exact(w):
    """
    Exact closed-form KWW(beta_K = 0.5) susceptibility using the Faddeeva function:
      L[exp(-sqrt(t))](s) = 1/s - (sqrt(pi) / (2 s^(3/2))) * exp(1/(4s)) * erfc(1/(2 sqrt(s)))
      With z = i / (2 sqrt(s)) = i / (2 sqrt(i w)), note wofz(z) = exp(-z^2) erfc(-i z)
      so exp(1/(4s)) erfc(1/(2 sqrt(s))) = wofz(i / (2 sqrt(s))).
      Then chi*(w) = 1 - s L[phi](s) = (sqrt(pi) / (2 sqrt(s))) * wofz(i / (2 sqrt(s))),
      and chi''(w) = -Im[chi*(w)].
    """
    w = np.asarray(w, dtype=float)
    s = 1j * w
    sqrt_s = np.sqrt(s)
    z = 1j / (2.0 * sqrt_s)
    chi_star = (np.sqrt(np.pi) / (2.0 * sqrt_s)) * special.wofz(z)
    return -np.imag(chi_star)


def kww_chi_pp(w, beta):
    """
    High-precision KWW susceptibility loss:
      chi''(w) = w * int_0^inf exp(-t^beta) cos(w*t) dt.
    Exact closed forms for beta=1.0 and beta=0.5.
    For general 0 < beta < 1, use variable substitution / asymptotic series:
      - At large w (w > 15): exact asymptotic series
          chi''(w) = -sum_{k=1}^K (-1)^k * Gamma(k*beta + 1)/k! * sin(pi*k*beta/2) * w^(-k*beta)
        (divergent series truncated at smallest term, or use contour deformation!)
      - Even better, for ALL w > 0: rotate contour t = r * exp(-i*theta) or evaluate
        chi*(w) = 1 - i*w * int_0^inf exp(-t^beta - i*w*t) dt
        Rotate t = u * exp(-i*phi) with phi = pi/2 - eps (say phi = pi/2 * 0.85 so
        Re(i*w*t) = w*u*sin(phi) > 0 AND Re(t^beta) = u^beta cos(beta*phi) > 0)!
        Wait: since 0 < beta <= 1 and 0 < phi < pi/2, BOTH exp(-t^beta) AND exp(-i*w*t)
        decay exponentially fast along the ray t = u * exp(-i*phi)!
        For phi = pi/2, t = -i u, i*w*t = +w*u (pure exponential decay!),
        t^beta = u^beta exp(-i*pi*beta/2), Re(t^beta) = u^beta cos(pi*beta/2) > 0 for beta < 1!
        NO OSCILLATION AT ALL along the imaginary axis t = -i u!!
    WAIT: verify analyticity: exp(-t^beta - i*w*t) is holomorphic in the open 4th quadrant
    Re(t) > 0, Im(t) < 0, and vanishes as |t|->inf on the arc -pi/2 <= arg(t) <= 0 for w > 0, 0 < beta < 1!
    So chi*(w) = 1 - w * int_0^inf exp(-w*u - u^beta * exp(-i*pi*beta/2)) du!
    Setting x = w*u: chi*(w) = 1 - int_0^inf exp(-x - (x/w)^beta * exp(-i*pi*beta/2)) dx!
    Imaginary part (note chi'' = -Im[chi*]):
      chi''_KWW(w, beta) = int_0^inf exp(-x - (x/w)^beta cos(pi*beta/2)) * sin((x/w)^beta sin(pi*beta/2)) dx  [wait check sign!]
    Let's check sign: -Im[1 - int e^{-x - a - ib} dx] = +Im[int e^{-x-a}(cos b + i sin b) dx]
      since -( -i ) = +i! Wait: exp(-u^beta e^{-i pi beta/2}) = exp(-u^beta cos + i u^beta sin),
      so Im = +sin((x/w)^beta sin(pi*beta/2))!
      Check beta -> 1: sin(pi/2)=1, cos=0 -> int e^{-x} sin(x/w) dx = (1/w)/(1 + 1/w^2) = w/(1+w^2). EXACT!!
    """
    w = np.atleast_1d(np.asarray(w, dtype=float))
    if abs(beta - 1.0) < 1e-12:
        return debye_chi_pp(w)
    if abs(beta - 0.5) < 1e-12:
        return kww_chi_pp_half_exact(w)
    cb = np.cos(0.5 * np.pi * beta)
    sb = np.sin(0.5 * np.pi * beta)
    out = np.empty_like(w)
    # Gauss-Laguerre is noisy for small w (oscillatory in x); switch between x = w*u
    # (for large w) and y = (x/w)^beta (for small w), using adaptive quad for machine precision!
    for i, wi in enumerate(w):
        if wi >= 0.5:
            def integ_x(x):
                a = (x / wi) ** beta
                return np.exp(-x - a * cb) * np.sin(a * sb)
            val, _ = integrate.quad(integ_x, 0.0, np.inf, epsabs=1e-13, epsrel=1e-10, limit=250)
            out[i] = val
        else:
            # For small w, use standard Laplace integral in t with moderate rotation phi
            # along real-rotated ray: chi''(w) = w * Re int_0^inf e^{-t^beta} cos(wt) dt
            # Better: rotate to t = u * exp(-i*phi) with tan(phi) small enough that (u^beta sin(beta*phi)) doesn't oscillate
            # Actually at small w, chi''(w) ~ w * Gamma(1 + 1/beta) / beta; direct quad with weight='cos' or u^beta!
            # Use ray phi = min(0.5*pi*0.15, ...): no, just t^beta = v => t = v^(1/beta) works cleanly with weight!
            def integ_t(t):
                return np.exp(-(t ** beta))
            val, _ = integrate.quad(integ_t, 0.0, 60.0 ** (1.0 / beta), weight="cos", wvar=wi,
                                    epsabs=1e-13, epsrel=1e-10, limit=400)
            out[i] = wi * val
    return out


# ---------------------------------------------------------------------------
# Peak normalization and shape metrics
# ---------------------------------------------------------------------------

def analyze_shape(func, log10_grid=None):
    """
    Given positive susceptibility function func(w), find exact peak (w_max, y_max),
    FWHM w_{1/2} in decades, low- and high-frequency half-max offsets, and
    minimum log-derivative slope beta_min(Omega_max) = -min_{1 < w/w_max <= Omega_max} d log10 y / d log10 w.
    """
    if log10_grid is None:
        log10_grid = np.linspace(-5.0, 6.0, 4401)
    w = 10.0 ** log10_grid
    y = func(w)
    idx = int(np.argmax(y))
    # Refine peak on fine local grid
    lo = log10_grid[max(0, idx - 3)]
    hi = log10_grid[min(len(log10_grid) - 1, idx + 3)]
    res = optimize.minimize_scalar(lambda lx: -float(np.squeeze(func(10.0 ** lx))),
                                   bounds=(lo, hi), method="bounded", options={"xatol": 1e-8})
    lwm = res.x
    wm = 10.0 ** lwm
    ym = float(np.squeeze(func(wm)))

    # Half-maximum crossings relative to lwm
    def f_half(dl):
        return float(np.squeeze(func(10.0 ** (lwm + dl)))) - 0.5 * ym

    dl_lo = optimize.brentq(f_half, -3.5, 0.0, xtol=1e-7)
    dl_hi = optimize.brentq(f_half, 0.0, 5.5, xtol=1e-7)
    w_half = dl_hi - dl_lo
    asym = dl_hi / (-dl_lo)

    # Fine normalized grid from -2.5 to +5.0 decades for derivatives
    dl = np.linspace(-2.5, 5.0, 3001)
    yn = np.asarray(func(wm * (10.0 ** dl)), dtype=float) / ym
    lny = np.log10(np.maximum(yn, 1e-300))
    dslope = np.gradient(lny, dl)  # d log10 chi'' / d log10 (nu/nu_max)

    windows = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
    beta_win = {}
    loc_win = {}
    for om in windows:
        mask = (dl > 0.05) & (dl <= om)
        neg_s = -dslope[mask]
        im = int(np.argmax(neg_s))
        beta_win[f"{om:.1f}"] = float(neg_s[im])
        loc_win[f"{om:.1f}"] = float(dl[mask][im])

    return {
        "log10_wmax": float(lwm),
        "ymax": float(ym),
        "w_half": float(w_half),
        "dl_lo": float(dl_lo),
        "dl_hi": float(dl_hi),
        "asym": float(asym),
        "beta_win": beta_win,
        "loc_win": loc_win,
        "_dl": dl,
        "_yn": yn,
    }


def fit_curve_log(dl_target, yn_target, model_fn, p0, bounds, window=(-1.0, 2.0)):
    """Fit peak-normalized model curve (with free amplitude & shift) to target in log10 space."""
    mask = (dl_target >= window[0]) & (dl_target <= window[1]) & (yn_target > 1e-6)
    x = dl_target[mask]
    lt = np.log10(yn_target[mask])

    def resid(params):
        log_amp, log_shift = params[0], params[1]
        mp = params[2:]
        ym = np.asarray(model_fn(10.0 ** (x - log_shift), *mp), dtype=float)
        return np.log10(np.maximum(ym, 1e-300)) + log_amp - lt

    res = optimize.least_squares(resid, p0, bounds=bounds, xtol=1e-8, ftol=1e-8)
    rmse = float(np.sqrt(np.mean(res.fun ** 2)))
    max_abs = float(np.max(np.abs(res.fun)))
    return res.x, rmse, max_abs


def part1_verify_and_audit():
    print("=== Part 1: Verify susceptibility kernels & estimator/window bias ===")
    # 1a. Verify GG grid vs adaptive quadrature
    gg_err = []
    for w_test in [1e-2, 1.0, 10.0, 100.0, 1000.0]:
        v_grid = float(gg_chi_pp(w_test, 2.0, 0.5)[0])
        v_quad, _ = gg_chi_pp_quad(w_test, 2.0, 0.5)
        rel = abs(v_grid - v_quad) / max(v_quad, 1e-30)
        gg_err.append((w_test, v_grid, v_quad, rel))
    max_gg_err = max(e[3] for e in gg_err)
    print(f"  GG(2,0.5) grid vs quad max rel err: {max_gg_err:.2e}")

    # Verify GG asymptotic slope at w = 1e4
    asymp_coeff = gg_norm(2.0, 0.5) * (0.5 * np.pi / np.sin(0.25 * np.pi))
    w_hi = 1e4
    v_hi, _ = gg_chi_pp_quad(w_hi, 2.0, 0.5)
    v_as = asymp_coeff * (w_hi ** -0.5)
    print(f"  GG(2,0.5) w=1e4 numeric={v_hi:.8e} vs asymptote={v_as:.8e} (rel={abs(v_hi-v_as)/v_as:.2e})")

    # 1b. Verify KWW contour integral vs exact Faddeeva at beta=0.5 and Debye at beta=1.0
    kww_err = []
    for w_test in [0.05, 0.2, 0.5, 1.0, 5.0, 50.0, 500.0]:
        v_ex = float(kww_chi_pp_half_exact(w_test))
        # Evaluate general contour path manually
        cb = sb = np.sqrt(0.5)
        if w_test >= 0.5:
            val, _ = integrate.quad(lambda x: np.exp(-x - np.sqrt(x / w_test) * cb) * np.sin(np.sqrt(x / w_test) * sb),
                                    0.0, np.inf, epsabs=1e-13, epsrel=1e-10, limit=250)
        else:
            val0, _ = integrate.quad(lambda t: np.exp(-np.sqrt(t)), 0.0, 3600.0, weight="cos", wvar=w_test,
                                     epsabs=1e-13, epsrel=1e-10, limit=400)
            val = w_test * val0
        kww_err.append(abs(val - v_ex) / max(abs(v_ex), 1e-30))
    print(f"  KWW(0.5) general integral vs Faddeeva exact max rel err: {max(kww_err):.2e}")

    # 1c. Build full estimator table across GG(2,beta), CD(beta), KWW(beta)
    rows = []
    configs = (
        [("GG_a2", b, lambda w, b=b: gg_chi_pp(w, 2.0, b)) for b in [0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.67, 0.70, 0.80, 0.90]] +
        [("GG_a1", 0.50, lambda w: gg_chi_pp(w, 1.0, 0.50)),
         ("GG_a1.5", 0.50, lambda w: gg_chi_pp(w, 1.5, 0.50)),
         ("GG_a3", 0.50, lambda w: gg_chi_pp(w, 3.0, 0.50))] +
        [("CD", b, lambda w, b=b: cd_chi_pp(w, b)) for b in [0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.67, 0.70, 0.80, 0.90, 1.00]] +
        [("KWW", b, lambda w, b=b: kww_chi_pp(w, b)) for b in [0.40, 0.45, 0.50, 0.52, 0.55, 0.60, 0.65, 0.67, 0.70, 0.73, 0.80, 0.90, 1.00]]
    )
    shapes = {}
    for fam, b, fn in configs:
        sh = analyze_shape(fn)
        shapes[(fam, b)] = sh
        row = {
            "family": fam,
            "beta_param": b,
            "w_half_dec": round(sh["w_half"], 5),
            "asym": round(sh["asym"], 5),
            "beta_min_1.0": round(sh["beta_win"]["1.0"], 5),
            "beta_min_1.5": round(sh["beta_win"]["1.5"], 5),
            "beta_min_2.0": round(sh["beta_win"]["2.0"], 5),
            "beta_min_2.5": round(sh["beta_win"]["2.5"], 5),
            "beta_min_3.0": round(sh["beta_win"]["3.0"], 5),
            "beta_min_5.0": round(sh["beta_win"]["5.0"], 5),
            "loc_max_slope_2.0": round(sh["loc_win"]["2.0"], 4),
            "loc_max_slope_5.0": round(sh["loc_win"]["5.0"], 4),
        }
        rows.append(row)
        if b in (0.50, 0.67, 1.00) or fam in ("GG_a1", "GG_a3"):
            print(f"  {fam:8s} b={b:.2f}: w_1/2={sh['w_half']:.4f} dec | asym={sh['asym']:.3f} | "
                  f"beta_min(1.5,2.0,3.0,5.0)=({sh['beta_win']['1.5']:.3f}, {sh['beta_win']['2.0']:.3f}, "
                  f"{sh['beta_win']['3.0']:.3f}, {sh['beta_win']['5.0']:.3f})")

    with open(OUT_DIR / "estimator_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # 1d. Cross-model fit equivalence matrix: KWW(0.67) vs GG(2, 0.5) vs CD(0.5) vs fitted CD/GG/KWW!
    cross_fits = {}
    dl_gg = shapes[("GG_a2", 0.50)]["_dl"]
    yn_gg = shapes[("GG_a2", 0.50)]["_yn"]
    for win_name, win in [("w_-1_1.5", (-1.0, 1.5)), ("w_-1_2.0", (-1.0, 2.0)), ("w_-1_2.5", (-1.0, 2.5)), ("w_-1_3.0", (-1.0, 3.0))]:
        # Fit CD to GG(2, 0.5)
        p_cd, rmse_cd, max_cd = fit_curve_log(dl_gg, yn_gg, cd_chi_pp, [0.0, 0.0, 0.5], ([-2, -2, 0.1], [2, 2, 1.0]), window=win)
        # Fit KWW to GG(2, 0.5)
        p_kw, rmse_kw, max_kw = fit_curve_log(dl_gg, yn_gg, kww_chi_pp, [0.0, 0.0, 0.6], ([-2, -2, 0.2], [2, 2, 1.0]), window=win)
        # Compare fixed KWW(0.67) to GG(2, 0.5)
        p_kw67, rmse_kw67, max_kw67 = fit_curve_log(dl_gg, yn_gg, lambda x: kww_chi_pp(x, 0.67), [0.0, 0.0], ([-2, -2], [2, 2]), window=win)
        # Compare fixed CD(0.50) to GG(2, 0.5)
        p_cd50, rmse_cd50, max_cd50 = fit_curve_log(dl_gg, yn_gg, lambda x: cd_chi_pp(x, 0.50), [0.0, 0.0], ([-2, -2], [2, 2]), window=win)
        # Also fit GG(2, beta) to KWW(0.67)
        dl_67 = shapes[("KWW", 0.67)]["_dl"]
        yn_67 = shapes[("KWW", 0.67)]["_yn"]
        p_gg_on_67, rmse_gg_on_67, max_gg_on_67 = fit_curve_log(
            dl_67, yn_67, lambda x, b: gg_chi_pp(x, 2.0, b), [0.0, 0.0, 0.55], ([-2, -2, 0.2], [2, 2, 1.2]), window=win
        )
        p_cd_on_67, rmse_cd_on_67, max_cd_on_67 = fit_curve_log(
            dl_67, yn_67, cd_chi_pp, [0.0, 0.0, 0.55], ([-2, -2, 0.2], [2, 2, 1.0]), window=win
        )
        # Fit KWW to CD(0.50)
        dl_cd50 = shapes[("CD", 0.50)]["_dl"]
        yn_cd50 = shapes[("CD", 0.50)]["_yn"]
        p_kw_on_cd50, rmse_kw_on_cd50, _ = fit_curve_log(
            dl_cd50, yn_cd50, kww_chi_pp, [0.0, 0.0, 0.65], ([-2, -2, 0.2], [2, 2, 1.0]), window=win
        )
        cross_fits[win_name] = {
            "CD_on_GG2_0.5": {"beta_CD": float(p_cd[2]), "rmse_log10": rmse_cd, "max_abs_log10": max_cd},
            "KWW_on_GG2_0.5": {"beta_KWW": float(p_kw[2]), "rmse_log10": rmse_kw, "max_abs_log10": max_kw},
            "fixed_KWW0.67_on_GG2_0.5": {"rmse_log10": rmse_kw67, "max_abs_log10": max_kw67},
            "fixed_CD0.50_on_GG2_0.5": {"rmse_log10": rmse_cd50, "max_abs_log10": max_cd50},
            "GG2_on_KWW0.67": {"beta_GG": float(p_gg_on_67[2]), "rmse_log10": rmse_gg_on_67, "max_abs_log10": max_gg_on_67},
            "CD_on_KWW0.67": {"beta_CD": float(p_cd_on_67[2]), "rmse_log10": rmse_cd_on_67, "max_abs_log10": max_cd_on_67},
            "KWW_on_CD0.50": {"beta_KWW": float(p_kw_on_cd50[2]), "rmse_log10": rmse_kw_on_cd50},
        }
        print(f"  [{win_name}] CD->GG(2,0.5): b_CD={p_cd[2]:.4f} (rmse={rmse_cd:.4f}) | "
              f"KWW->GG(2,0.5): b_K={p_kw[2]:.4f} (rmse={rmse_kw:.4f}) | "
              f"fixed KWW(0.67)->GG(2,0.5): rmse={rmse_kw67:.4f} | "
              f"GG(2)->KWW(0.67): b_GG={p_gg_on_67[2]:.4f} (rmse={rmse_gg_on_67:.4f}) | "
              f"CD->KWW(0.67): b_CD={p_cd_on_67[2]:.4f} (rmse={rmse_cd_on_67:.4f})")

    return {
        "gg_grid_vs_quad_max_rel_err": float(max_gg_err),
        "gg_asymptote_rel_err_at_1e4": float(abs(v_hi - v_as) / v_as),
        "kww_half_contour_vs_faddeeva_max_rel_err": float(max(kww_err)),
        "estimator_rows": rows,
        "cross_model_fits": cross_fits,
        "key_gg2_0.5": {k: v for k, v in shapes[("GG_a2", 0.50)].items() if not k.startswith("_")},
        "key_kww_0.67": {k: v for k, v in shapes[("KWW", 0.67)].items() if not k.startswith("_")},
        "key_cd_0.50": {k: v for k, v in shapes[("CD", 0.50)].items() if not k.startswith("_")},
    }


def part2_modulus_vs_compliance():
    """
    Exact mapping between modulus G*(w) = G' + i G'' and retardation compliance
    J*_ret(w) = 1/G*(w) - 1/(i*w*eta0), where J''_ret(w) = -Im[J*_ret(w)].
    Test on:
      (a) Maxwell liquid + CD modulus: G*(w) = G_inf * [1 - (1 + i w tau)^(-beta)]
          (verify eta0 = G_inf * beta * tau analytically! Check J''_ret >= 0!)
      (b) Maxwell liquid + GG(2, 0.5) modulus: G*(w) = G_inf * int G_GG(ln t) iwt/(1+iwt) d(ln t)
          (verify eta0 = G_inf * <tau> analytically!)
    Also check the inverse (CD compliance J*_ret -> modulus G'').
    """
    print("=== Part 2: Exact Modulus (G'') vs Retardation Compliance (J''_ret) Mapping ===")
    results = {}
    for beta in [0.40, 0.50, 0.60, 0.67, 0.80, 1.00]:
        def G_star_cd(w, b=beta):
            return 1.0 - (1.0 + 1j * w) ** (-b)
        eta0 = beta  # lim_{w->0} G*(w)/(iw) = b
        def Jret_pp(w, b=beta):
            Gs = G_star_cd(w, b)
            Jr = 1.0 / Gs - 1.0 / (1j * w * eta0)
            return -np.imag(Jr)
        sh_G = analyze_shape(lambda w, b=beta: np.imag(G_star_cd(w, b)))
        if beta < 1.0:
            sh_J = analyze_shape(Jret_pp)
            # Check ratio of peak frequencies and high-freq limit ratio
            shift_dec = sh_J["log10_wmax"] - sh_G["log10_wmax"]
            # Also verify asymptotic relation J''_ret(w) / G''(w) -> 1 / G_inf^2 = 1
            w_big = 1e4
            ratio_hi = float(Jret_pp(w_big) / np.imag(G_star_cd(w_big)))
            # Fit GG(2, beta) to J''_ret
            res_entry = {
                "beta_CD_modulus": beta,
                "G_w_half": sh_G["w_half"],
                "G_beta_min_2.0": sh_G["beta_win"]["2.0"],
                "Jret_w_half": sh_J["w_half"],
                "Jret_beta_min_2.0": sh_J["beta_win"]["2.0"],
                "Jret_minus_G_log10_wmax": float(shift_dec),
                "high_freq_ratio_Jret_over_Gpp_at_1e4": ratio_hi,
            }
            print(f"  CD_G beta={beta:.2f}: G'' w1/2={sh_G['w_half']:.4f}, b_min(2)={sh_G['beta_win']['2.0']:.3f} | "
                  f"J''_ret w1/2={sh_J['w_half']:.4f}, b_min(2)={sh_J['beta_win']['2.0']:.3f} | "
                  f"shift={shift_dec:+.3f} dec | J/G@1e4={ratio_hi:.5f}")
        else:
            res_entry = {
                "beta_CD_modulus": 1.0,
                "G_w_half": sh_G["w_half"],
                "G_beta_min_2.0": sh_G["beta_win"]["2.0"],
                "Jret_note": "exact zero (pure Maxwell has J_ret = 0 identically)",
            }
            print(f"  CD_G beta=1.00 (Maxwell): G'' w1/2={sh_G['w_half']:.4f}, J''_ret == 0 identically")
        results[f"CD_modulus_beta_{beta:.2f}"] = res_entry

    # GG(2, 0.5) modulus -> J''_ret
    u = np.linspace(-35.0, 6.0, 12000)
    du = u[1] - u[0]
    g = gg_log_dist(u, 2.0, 0.5)
    wt = np.full_like(u, du)
    wt[0] *= 0.5
    wt[-1] *= 0.5
    gw = g * wt
    eta0_gg = float(np.sum(gw * np.exp(u)))  # <tau/tau0>
    # Exact analytical <tau/tau0> for GG(alpha, beta): (alpha/beta)^(1/alpha) * Gamma((beta+1)/alpha)/Gamma(beta/alpha)
    eta0_exact = (4.0 ** 0.5) * special.gamma(1.5 / 2.0) / special.gamma(0.25)
    print(f"  GG(2,0.5) <tau/tau0>: grid={eta0_gg:.8f} vs exact={eta0_exact:.8f}")

    def G_star_gg(w):
        w = np.atleast_1d(np.asarray(w, dtype=float))
        out = np.empty(len(w), dtype=complex)
        for i in range(0, len(w), 128):
            wt_mat = w[i:i + 128, None] * np.exp(u[None, :])
            ker = (1j * wt_mat) / (1.0 + 1j * wt_mat)
            out[i:i + 128] = ker @ gw
        return out

    sh_G_gg = analyze_shape(lambda w: np.imag(G_star_gg(w)))
    sh_J_gg = analyze_shape(lambda w: -np.imag(1.0 / G_star_gg(w) - 1.0 / (1j * w * eta0_exact)))
    shift_gg = sh_J_gg["log10_wmax"] - sh_G_gg["log10_wmax"]
    print(f"  GG(2,0.5) modulus: G'' w1/2={sh_G_gg['w_half']:.4f}, b_min(2)={sh_G_gg['beta_win']['2.0']:.3f} | "
          f"J''_ret w1/2={sh_J_gg['w_half']:.4f}, b_min(2)={sh_J_gg['beta_win']['2.0']:.3f} | "
          f"shift={shift_gg:+.3f} dec")
    results["GG_2_0.5_modulus"] = {
        "eta0_exact": float(eta0_exact),
        "eta0_grid_rel_err": float(abs(eta0_gg - eta0_exact) / eta0_exact),
        "G_w_half": sh_G_gg["w_half"],
        "G_beta_min_2.0": sh_G_gg["beta_win"]["2.0"],
        "G_beta_min_3.0": sh_G_gg["beta_win"]["3.0"],
        "Jret_w_half": sh_J_gg["w_half"],
        "Jret_beta_min_2.0": sh_J_gg["beta_win"]["2.0"],
        "Jret_beta_min_3.0": sh_J_gg["beta_win"]["3.0"],
        "Jret_minus_G_log10_wmax": float(shift_gg),
    }

    # Check exact CD compliance -> modulus inversion: J*(w) = J_inf + dJ*(1+iwt)^(-beta) + 1/(iw*eta0)
    # Note: for small dJ/J_inf=1 and large eta_r=3, G'' shifts lower; for realistic supercooled
    # parameters (dJ/J_inf=3..10, eta_r=eta0/(G_inf*tau)=0.5..3), G'' broadens AND shifts HIGHER!
    def G_from_CD_J(w, beta=0.5, dj=1.0, eta_ratio=3.0):
        Js = 1.0 + dj * (1.0 + 1j * w) ** (-beta) + 1.0 / (1j * w * eta_ratio)
        return 1.0 / Js
    sh_Jsrc = analyze_shape(lambda w: cd_chi_pp(w, 0.5))
    cd_inv_grid = {}
    for dj, er in [(1.0, 3.0), (3.0, 3.0), (5.0, 1.0), (10.0, 0.5)]:
        sh_Gi = analyze_shape(lambda w, d=dj, e=er: np.imag(G_from_CD_J(w, 0.5, d, e)))
        cd_inv_grid[f"dJ_{dj:.0f}_etaR_{er:.1f}"] = {
            "dJ_over_Jinf": dj, "eta0_over_Ginf_tau": er,
            "Jret_w_half": sh_Jsrc["w_half"], "Jret_beta_min_2.0": sh_Jsrc["beta_win"]["2.0"],
            "G_w_half": sh_Gi["w_half"], "G_beta_min_2.0": sh_Gi["beta_win"]["2.0"],
            "G_beta_min_3.0": sh_Gi["beta_win"]["3.0"],
            "G_minus_Jret_log10_wmax": float(sh_Gi["log10_wmax"] - sh_Jsrc["log10_wmax"]),
        }
        print(f"  CD(0.5) J_ret->G'' (dJ/Jinf={dj:.0f}, eta_r={er:.1f}): "
              f"G'' w1/2={sh_Gi['w_half']:.4f}, b_min(2)={sh_Gi['beta_win']['2.0']:.3f}, "
              f"G-J shift={sh_Gi['log10_wmax']-sh_Jsrc['log10_wmax']:+.3f} dec")
    results["CD_0.5_compliance_to_modulus_grid"] = cd_inv_grid
    results["CD_0.5_compliance_to_modulus_example"] = cd_inv_grid["dJ_5_etaR_1.0"]
    return results


def part3_self_cross_superposition():
    """
    Exact two-component self + cross-correlation superposition:
      chi''(w) = (1 - f) * chi''_self(w; tau_s) + f * chi''_cross(w; tau_c)
    where BOTH components are normalized to unit relaxation strength:
      (2/pi) int chi''(w) d(ln w) = 1.
    Under Kirkwood relation g_K = 1 + Delta_chi_cross / Delta_chi_self,
      f = (g_K - 1) / g_K   for g_K >= 1 (positive/parallel cross-correlations).
    For antiparallel cross-correlations (0 < g_K < 1), f = (g_K - 1)/g_K < 0;
    we flag whether chi''(w) stays strictly non-negative everywhere.
    We take chi''_self = GG(alpha=2, beta=0.5) and chi''_cross = Debye (narrowest, beta_c=1)
    with frequency ratio r = w_c / w_s in [0.003, 3.0].
    """
    print("=== Part 3: Exact Self + Cross-Correlation Superposition Phase Diagram ===")
    # Precompute GG(2, 0.5) unit-strength interpolator in log10(w/w_s)
    lg_ref = np.linspace(-8.0, 9.0, 6801)
    gg_ref = gg_chi_pp(10.0 ** lg_ref, 2.0, 0.5)
    # Normalize so (2/pi) int chi'' d(ln w) = 1 (note GG already has area pi/2, verify!)
    area_gg = float(np.trapezoid(gg_ref, lg_ref * np.log(10.0)) * 2.0 / np.pi)
    gg_ref /= area_gg
    # Normalize so w_s = 1 is peak frequency of self component
    sh_self = analyze_shape(lambda w: np.interp(np.log10(w), lg_ref, gg_ref))
    lg_self = lg_ref - sh_self["log10_wmax"]
    # Also note peak frequency of Debye w/(1+w^2) is w_c = 1, area = pi/2 => (2/pi)*area = 1.000
    print(f"  GG(2,0.5) normalized integral check: {area_gg:.6f} (exact=1.0), self peak shift={sh_self['log10_wmax']:.4f}")

    def chi_tot(w, gK, r):
        f = (gK - 1.0) / gK
        lw = np.log10(w)
        # Note: np.interp with asymptotic tails for out-of-range
        c_self = np.interp(lw, lg_self, gg_ref, left=0.0, right=0.0)
        # Debye with unit strength (2/pi)*int = 1 has peak height 0.5 at w/r = 1
        wr = w / r
        c_cross = wr / (1.0 + wr * wr)
        return (1.0 - f) * c_self + f * c_cross

    gK_vals = [0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0]
    r_vals = [0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0]
    rows = []
    # Also compute exact asymptotic high-frequency crossover lemma:
    # For w >> max(1, r), c_self ~ A_s w^(-1/2), c_cross ~ r w^(-1)
    # Ratio c_cross/c_self = (f / (1-f)) * (r / A_s) * w^(-1/2) = (gK - 1) * (r / A_s) * w^(-1/2)
    # So the cross-mode dominates ONLY below w_x = [(gK - 1) * r / A_s]^2!
    # Above w_x, the TRUE asymptotic slope reverts to -1/2!
    # Exact asymptotic coefficient A_s for unit-strength GG(2, 0.5) in units of peak frequency w_s:
    # chi''_GG(w) ~ N_GG * (pi/2) / sin(pi/4) * (w*tau0)^(-1/2) = (pi / Gamma(1/4)) * (w*tau0)^(-1/2).
    # Divide by pi/2 for (2/pi)*int chi'' d(ln w) = 1 -> (2 / Gamma(1/4)) * (w*tau0)^(-1/2),
    # Wait: Debye integral int w/(1+w^2) d(ln w) = pi/2, so GG(2,0.5) integral over d(ln w) is ALREADY pi/2!
    # Therefore exact unit-strength A_s (evaluated at w = omega / omega_s, where omega_raw = omega_s * w) is:
    # A_s = (pi / Gamma(1/4)) / sqrt(w_s). Verify numerically at w = 10^6!
    w_s = 10.0 ** sh_self["log10_wmax"]
    A_s_exact = float((np.pi / special.gamma(0.25)) / np.sqrt(w_s))
    A_s_num = float(gg_ref[np.argmin(np.abs(lg_self - 6.0))] * (10.0 ** 3.0))
    A_s = A_s_exact
    print(f"  Self high-freq amplitude A_s (in units of w_s): exact={A_s_exact:.6f}, num@1e6={A_s_num:.6f}")

    for gK in gK_vals:
        for r in r_vals:
            f = (gK - 1.0) / gK
            lw_grid = np.linspace(-4.0, 4.5, 3401)
            y = chi_tot(10.0 ** lw_grid, gK, r)
            if np.min(y) <= -1e-6:
                rows.append({
                    "g_K": gK, "r_wc_ws": r, "f_weight": round(f, 5), "admissible": 0,
                    "n_peaks": 0, "w_half": None, "beta_min_1.5": None, "beta_min_2.0": None,
                    "beta_min_3.0": None, "log10_wmax_over_ws": None, "log10_wx_over_ws": None,
                    "rmse_vs_GG2_0.5": None,
                })
                continue
            # Count local maxima (peaks)
            dy = np.diff(y)
            peaks = np.where((dy[:-1] > 0) & (dy[1:] <= 0) & (y[1:-1] > 0.02 * np.max(y)))[0] + 1
            n_peaks = len(peaks)
            # Analyze around the GLOBAL peak
            im = int(np.argmax(y))
            lwm = lw_grid[im]
            ym = y[im]
            yn = y / ym
            dl = lw_grid - lwm
            # Half-max crossing (walk outward from peak so bimodal peaks report global-peak FWHM if crossed)
            left_idx = np.where((lw_grid < lwm) & (yn < 0.5))[0]
            right_idx = np.where((lw_grid > lwm) & (yn < 0.5))[0]
            w_half = float(lw_grid[right_idx[0]] - lw_grid[left_idx[-1]]) if (len(left_idx) and len(right_idx)) else None
            lny = np.log10(np.maximum(yn, 1e-300))
            dslope = np.gradient(lny, dl)
            b_wins = {}
            for om in [1.5, 2.0, 3.0]:
                mk = (dl > 0.05) & (dl <= om)
                b_wins[om] = float(-np.min(dslope[mk])) if np.any(mk) else None
            # RMSE vs peak-normalized GG(2, 0.5) on [-1.0, 2.0]
            mk_fit = (dl >= -1.0) & (dl <= 2.0) & (yn > 1e-5)
            y_gg_cmp = np.interp(dl[mk_fit], lg_self, gg_ref) / np.max(gg_ref)
            rmse_gg = float(np.sqrt(np.mean((np.log10(yn[mk_fit]) - np.log10(np.maximum(y_gg_cmp, 1e-300))) ** 2)))
            wx = ((gK - 1.0) * r / A_s) ** 2 if gK > 1.0 else None
            rows.append({
                "g_K": gK, "r_wc_ws": r, "f_weight": round(f, 5), "admissible": 1,
                "n_peaks": n_peaks,
                "w_half": round(w_half, 4) if w_half is not None else None,
                "beta_min_1.5": round(b_wins[1.5], 4) if b_wins[1.5] is not None else None,
                "beta_min_2.0": round(b_wins[2.0], 4) if b_wins[2.0] is not None else None,
                "beta_min_3.0": round(b_wins[3.0], 4) if b_wins[3.0] is not None else None,
                "log10_wmax_over_ws": round(float(lwm), 4),
                "log10_wx_over_ws": round(float(np.log10(wx)), 4) if (wx and wx > 0) else None,
                "rmse_vs_GG2_0.5": round(rmse_gg, 4),
            })

    with open(OUT_DIR / "self_cross_phase.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Print key slice at r = 0.2, 0.5, 1.0 and g_K = 1..10
    for r in [0.1, 0.3, 0.5, 1.0]:
        sub = [x for x in rows if x["r_wc_ws"] == r and x["g_K"] in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0)]
        msg = " | ".join(f"g={x['g_K']}:b2={x['beta_min_2.0']:.3f},w={x['w_half']:.2f},p={x['n_peaks']}"
                         for x in sub if x["admissible"] and x["beta_min_2.0"] is not None)
        print(f"  r={r:.1f}: {msg}")

    # Also test antiparallel physically admissible subtraction: chi_tot = chi_self(1) - eps*Debye(r) >= 0
    # Compute maximum admissible cancellation fraction f_max_anti(r) and resulting beta_min
    anti_summary = []
    for r in [0.2, 0.5, 1.0, 1.5]:
        lw_grid = np.linspace(-3.0, 4.0, 2801)
        c_s = np.interp(lw_grid, lg_self, gg_ref)
        wr = (10.0 ** lw_grid) / r
        c_c = wr / (1.0 + wr * wr)
        eps_max = float(np.min(c_s[c_c > 1e-6] / c_c[c_c > 1e-6]))
        gK_min = max(0.0, 1.0 - eps_max)
        # Evaluate at 0.5 * eps_max
        y = c_s - 0.5 * eps_max * c_c
        im = int(np.argmax(y))
        dl = lw_grid - lw_grid[im]
        yn = y / y[im]
        mk = (dl > 0.05) & (dl <= 2.0)
        bmin = float(-np.min(np.gradient(np.log10(np.maximum(yn, 1e-300)), dl)[mk]))
        l_idx = np.where((dl < 0) & (yn < 0.5))[0][-1]
        r_idx = np.where((dl > 0) & (yn < 0.5))[0][0]
        anti_summary.append({
            "r_wc_ws": r, "eps_max": round(eps_max, 4), "gK_min_admissible": round(gK_min, 4),
            "at_half_eps_max_gK": round(1.0 - 0.5 * eps_max, 4),
            "at_half_eps_max_beta_min_2.0": round(bmin, 4),
            "at_half_eps_max_w_half": round(float(dl[r_idx] - dl[l_idx]), 4),
        })
    print("  Antiparallel positivity bound:", anti_summary)

    # Crossover lemma: exact analytic prediction for high-freq dominance w_x = [(g_K - 1) * r / A_s]^2
    # Check effective derivative slope at w = 10^1.5, 10^2.0 when g_K=3, r=1
    return {
        "A_self_high_freq": A_s,
        "exact_crossover_formula": "omega_x / omega_s = ((g_K - 1) * r / A_self)^2; for omega >> omega_x, slope returns to -1/2",
        "antiparallel_positivity_bound": anti_summary,
        "n_grid_points": len(rows),
    }


def main():
    p1 = part1_verify_and_audit()
    p2 = part2_modulus_vs_compliance()
    p3 = part3_self_cross_superposition()
    out = {"part1_estimator_audit": p1, "part2_modulus_vs_compliance": p2, "part3_self_cross": p3}
    with open(OUT_DIR / "theory_audit.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {OUT_DIR / 'theory_audit.json'}")


if __name__ == "__main__":
    main()
