#!/usr/bin/env python3
"""
analyze_all.py -- Unified analysis, convergence verification, 2208.11697 /
1905.00899 / 2403.03723 comparison, and publication-quality plotting for
PC-012163.
"""
import os, glob, json
import numpy as np
from scipy.optimize import curve_fit, brentq
from scipy.special import j0, j1, jv

_ROOT_DIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
DATA_DIR = os.path.join(_ROOT_DIR, "data")
PLOT_DIR = os.path.join(_ROOT_DIR, "plots")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(PLOT_DIR, exist_ok=True)

def bpl(w, A, a, b, c, wp):
    """Eq. (24) of Lewicki & Vaskonen (2208.11697)."""
    x = w / wp
    return A * (a + b)**c / (b * x**(-a/c) + a * x**(b/c))**c

def fit_bpl(w, S, sem=None, wmin=0.03, wmax=8.0):
    m = (w >= wmin) & (w <= wmax) & (S > 0)
    wm, Sm = w[m], S[m]
    if sem is not None:
        sm = np.maximum(sem[m] / Sm, 0.02)
    else:
        sm = np.full_like(Sm, 0.05)
    wp0 = wm[np.argmax(Sm)]
    A0 = Sm.max()
    def f_log(x, A, a, b, c, wp):
        return np.log(bpl(x, A, a, b, c, wp))
    popt, pcov = curve_fit(
        f_log, wm, np.log(Sm),
        p0=[A0, 2.0, 2.0, 2.0, np.clip(wp0, 0.1, 3.0)],
        sigma=sm, absolute_sigma=False,
        bounds=([1e-5, 0.2, 0.2, 0.2, 0.05], [1.0, 5.5, 5.5, 8.0, 6.0]),
        maxfev=20000
    )
    perr = np.sqrt(np.diag(pcov))
    # Compute chi2/dof in log space
    resid = (np.log(Sm) - f_log(wm, *popt)) / sm
    chi2_dof = np.sum(resid**2) / max(1, len(wm) - 5)
    return dict(
        A=float(popt[0]), A_err=float(perr[0]),
        a=float(popt[1]), a_err=float(perr[1]),
        b=float(popt[2]), b_err=float(perr[2]),
        c=float(popt[3]), c_err=float(perr[3]),
        wp=float(popt[4]), wp_err=float(perr[4]),
        chi2_dof=float(chi2_dof), wmin=float(wmin), wmax=float(wmax)
    )

def fit_power_law(x, y):
    m = (x > 0) & (y > 0)
    if np.sum(m) < 3:
        return np.nan, np.nan
    c, cov = np.polyfit(np.log(x[m]), np.log(y[m]), 1, cov=True)
    return float(c[0]), float(np.sqrt(cov[0, 0]))

def load_real_matrix(path):
    """Load per-realization S(w) matrix written by mc_gw (*.real.dat)."""
    w = None
    with open(path) as f:
        for line in f:
            if line.startswith('# w:'):
                w = np.array([float(x) for x in line.split()[2:]])
                break
    M = np.loadtxt(path)
    if M.ndim == 1:
        M = M[None, :]
    return w, M

def fit_bpl_bootstrap(w, M, wmin=0.03, wmax=8.0, n_boot=400, seed=12345):
    """Fit BPL to mean of realization matrix M (n_real x NF) and estimate
    realization-level statistical errors via bootstrap resampling over rows."""
    n_real = M.shape[0]
    S_mean = np.mean(M, axis=0)
    S_sem = np.std(M, axis=0, ddof=1) / np.sqrt(n_real) if n_real > 1 else np.zeros_like(S_mean)
    base = fit_bpl(w, S_mean, S_sem, wmin=wmin, wmax=wmax)
    m_cl = (w >= wmin) & (w <= wmax)
    I_cl = float(np.trapezoid(S_mean[m_cl], np.log(w[m_cl])))
    rng = np.random.default_rng(seed)
    keys = ("A", "a", "b", "c", "wp", "I_clean")
    samples = {k: [] for k in keys}
    for _ in range(n_boot):
        idx = rng.integers(0, n_real, size=n_real)
        Mb = M[idx]
        Sb = np.mean(Mb, axis=0)
        sb = np.std(Mb, axis=0, ddof=1) / np.sqrt(n_real)
        try:
            fb = fit_bpl(w, Sb, sb, wmin=wmin, wmax=wmax)
            for k in ("A", "a", "b", "c", "wp"):
                samples[k].append(fb[k])
            samples["I_clean"].append(float(np.trapezoid(Sb[m_cl], np.log(w[m_cl]))))
        except Exception:
            pass
    out = dict(base)
    out["I_clean"] = I_cl
    out["n_boot_ok"] = len(samples["A"])
    for k in keys:
        arr = np.array(samples[k])
        out[f"{k}_boot_std"] = float(np.std(arr, ddof=1)) if len(arr) > 2 else np.nan
        out[f"{k}_boot_q16"] = float(np.percentile(arr, 16)) if len(arr) > 2 else np.nan
        out[f"{k}_boot_q84"] = float(np.percentile(arr, 84)) if len(arr) > 2 else np.nan
    return out

def fit_bpl_paired_diff(w, M_a, M_b, wmin=0.03, wmax=8.0, n_boot=400, seed=12345):
    """Compute paired differences (A - B) and bootstrap standard errors / z-scores
    using identical realization resamples."""
    assert M_a.shape == M_b.shape
    n_real = M_a.shape[0]
    Sa, sea = np.mean(M_a, axis=0), np.std(M_a, axis=0, ddof=1) / np.sqrt(n_real)
    Sb, seb = np.mean(M_b, axis=0), np.std(M_b, axis=0, ddof=1) / np.sqrt(n_real)
    fa = fit_bpl(w, Sa, sea, wmin=wmin, wmax=wmax)
    fb = fit_bpl(w, Sb, seb, wmin=wmin, wmax=wmax)
    m_cl = (w >= wmin) & (w <= wmax)
    Ia = float(np.trapezoid(Sa[m_cl], np.log(w[m_cl])))
    Ib = float(np.trapezoid(Sb[m_cl], np.log(w[m_cl])))
    rng = np.random.default_rng(seed)
    keys = ("A", "a", "b", "c", "wp", "I_clean")
    diffs = {k: [] for k in keys}
    for _ in range(n_boot):
        idx = rng.integers(0, n_real, size=n_real)
        Ma_b, Mb_b = M_a[idx], M_b[idx]
        Sa_b = np.mean(Ma_b, axis=0); sea_b = np.std(Ma_b, axis=0, ddof=1) / np.sqrt(n_real)
        Sb_b = np.mean(Mb_b, axis=0); seb_b = np.std(Mb_b, axis=0, ddof=1) / np.sqrt(n_real)
        try:
            fa_b = fit_bpl(w, Sa_b, sea_b, wmin=wmin, wmax=wmax)
            fb_b = fit_bpl(w, Sb_b, seb_b, wmin=wmin, wmax=wmax)
            for k in ("A", "a", "b", "c", "wp"):
                diffs[k].append(fa_b[k] - fb_b[k])
            diffs["I_clean"].append(float(np.trapezoid(Sa_b[m_cl] - Sb_b[m_cl], np.log(w[m_cl]))))
        except Exception:
            pass
    fa["I_clean"] = Ia; fb["I_clean"] = Ib
    res = {"n_boot_ok": len(diffs["A"]), "wmin": float(wmin), "wmax": float(wmax)}
    for k in keys:
        arr = np.array(diffs[k])
        val = fa[k] - fb[k]
        sd = float(np.std(arr, ddof=1)) if len(arr) > 2 else np.nan
        res[k] = dict(
            val_a=float(fa[k]), val_b=float(fb[k]),
            diff=float(val), boot_std=sd,
            z_score=float(val / sd) if sd > 0 else np.nan,
            ci95=[float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))] if len(arr) > 2 else [np.nan, np.nan]
        )
    return res

def nonparam_stats_bootstrap(w, M, wmin=0.03, wmax=8.0, n_boot=400, seed=12345):
    """Non-parametric spectral observables (I_clean, S_peak, w_peak) with realization bootstrap."""
    n_real = M.shape[0]
    S_mean = np.mean(M, axis=0)
    m_cl = (w >= wmin) & (w <= wmax)
    m_pk = (w >= 0.05) & (w <= 3.0)
    I_cl = float(np.trapezoid(S_mean[m_cl], np.log(w[m_cl])))
    ipk = int(np.argmax(S_mean[m_pk]))
    Spk = float(S_mean[m_pk][ipk])
    wpk = float(w[m_pk][ipk])
    rng = np.random.default_rng(seed)
    Is, Sps, wps = [], [], []
    for _ in range(n_boot):
        Sb = np.mean(M[rng.integers(0, n_real, size=n_real)], axis=0)
        Is.append(float(np.trapezoid(Sb[m_cl], np.log(w[m_cl]))))
        j = int(np.argmax(Sb[m_pk]))
        Sps.append(float(Sb[m_pk][j]))
        wps.append(float(w[m_pk][j]))
    return dict(
        wmin=float(wmin), wmax=float(wmax),
        I_clean=I_cl, I_clean_boot_std=float(np.std(Is, ddof=1)),
        S_peak=Spk, S_peak_boot_std=float(np.std(Sps, ddof=1)),
        w_peak=wpk, w_peak_boot_std=float(np.std(wps, ddof=1)),
    )

def nonparam_paired_diff(w, M_a, M_b, wmin=0.03, wmax=8.0, n_boot=400, seed=12345):
    """Paired bootstrap differences for non-parametric observables (I_clean, S_peak)."""
    assert M_a.shape == M_b.shape
    n_real = M_a.shape[0]
    Sa, Sb = np.mean(M_a, axis=0), np.mean(M_b, axis=0)
    m_cl = (w >= wmin) & (w <= wmax)
    m_pk = (w >= 0.05) & (w <= 3.0)
    Ia = float(np.trapezoid(Sa[m_cl], np.log(w[m_cl])))
    Ib = float(np.trapezoid(Sb[m_cl], np.log(w[m_cl])))
    Spa = float(np.max(Sa[m_pk]))
    Spb = float(np.max(Sb[m_pk]))
    rng = np.random.default_rng(seed)
    dI, dSp = [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n_real, size=n_real)
        Sa_b, Sb_b = np.mean(M_a[idx], axis=0), np.mean(M_b[idx], axis=0)
        dI.append(float(np.trapezoid(Sa_b[m_cl] - Sb_b[m_cl], np.log(w[m_cl]))))
        dSp.append(float(np.max(Sa_b[m_pk]) - np.max(Sb_b[m_pk])))
    sdI = float(np.std(dI, ddof=1)); sdSp = float(np.std(dSp, ddof=1))
    return dict(
        wmin=float(wmin), wmax=float(wmax),
        I_clean=dict(val_a=Ia, val_b=Ib, diff=Ia-Ib, rel_pct=100*(Ia-Ib)/Ib, boot_std=sdI, z_score=(Ia-Ib)/sdI if sdI>0 else np.nan),
        S_peak=dict(val_a=Spa, val_b=Spb, diff=Spa-Spb, rel_pct=100*(Spa-Spb)/Spb, boot_std=sdSp, z_score=(Spa-Spb)/sdSp if sdSp>0 else np.nan),
    )

def sod_exact(x, t=0.4, cs2=1/3, pL=10.0, pR=1.0, x0=0.5):
    cs = np.sqrt(cs2)
    def f_star(ps):
        v_rare = np.tanh((cs/(1+cs2)) * np.log(pL/ps))
        eS, eR = ps/cs2, pR/cs2
        v_sh = np.sqrt((ps - pR)*(eS - eR) / ((eS + pR)*(eR + ps)))
        return v_rare - v_sh
    p_star = brentq(f_star, pR*1.0001, pL*0.9999)
    v_star = np.tanh((cs/(1+cs2)) * np.log(pL/p_star))
    w_star = (1+cs2)*p_star/cs2
    eR = pR/cs2
    v_shock = (w_star * v_star / (1 - v_star**2)) / (w_star/(1 - v_star**2) - p_star - eR)
    xi = (x - x0)/t
    w = np.empty_like(x); v = np.empty_like(x)
    xi_head = -cs
    xi_tail = (v_star - cs)/(1 - v_star*cs)
    for i, z in enumerate(xi):
        if z <= xi_head:
            w[i] = (1+cs2)*pL/cs2; v[i] = 0.0
        elif z < xi_tail:
            vv = (z + cs)/(1 + z*cs)
            v[i] = vv
            w[i] = ((1+cs2)*pL/cs2) * np.exp(-((1+cs2)/cs)*np.arctanh(vv))
        elif z < v_shock:
            w[i] = w_star; v[i] = v_star
        else:
            w[i] = (1+cs2)*pR/cs2; v[i] = 0.0
    return w, v, dict(p_star=p_star, v_star=v_star, w_star=w_star, v_shock=v_shock)

def load_ts(path):
    hdr = {}
    with open(path) as f:
        for line in f:
            if not line.startswith('#'): break
            for tok in line[1:].split():
                if '=' in tok:
                    k, v = tok.split('=', 1)
                    try: hdr[k] = float(v)
                    except ValueError: hdr[k] = v
    d = np.loadtxt(path)
    return hdr, d

def jinno_2019_d3(t, t_c, rho0_over_sigma, gp_c):
    """Exact analytic effective theory from Jinno, Seong, Takimoto & Um (1905.00899) Eqs. (4.37)-(4.39)."""
    delta = 10.0 / 13.0
    r = t / t_c
    inv_gp2 = (16.0/87.0)*rho0_over_sigma*(t**3 - (r**delta)*t_c**3) + (1.0/gp_c**2)*(r**delta)
    gp2 = 1.0 / inv_gp2
    rho0_rhop = (1.0/29.0)*rho0_over_sigma*(t**3 - (r**delta)*t_c**3) + (3.0/(16.0*gp_c**2))*(r**delta)
    rhop_over_rho0 = 1.0 / rho0_rhop
    inv_gs2 = (8.0/87.0)*rho0_over_sigma*(t**3 - (r**delta)*t_c**3) + (1.0/(2.0*gp_c**2))*(r**delta)
    gs = 1.0 / np.sqrt(inv_gs2)
    # w = (4/3)*rho, Trr_peak ~ w * (gp^2 - 1)
    Trr_est = (4.0/3.0) * (3.0/4.0) * rhop_over_rho0 * (gp2 - 1.0) # in units of w_+ = 4/3 rho0
    return dict(gp=np.sqrt(gp2), gs=gs, rhop_rho0=rhop_over_rho0, Trr_wplus=Trr_est)

def load_Tplus_bin(path):
    with open(path, 'rb') as f:
        nk, nth = np.frombuffer(f.read(8), dtype=np.int32)
        kgrid = np.frombuffer(f.read(8*nk), dtype=np.float64)
        gl_x = np.frombuffer(f.read(8*nth), dtype=np.float64)
        gl_w = np.frombuffer(f.read(8*nth), dtype=np.float64)
        times, mats = [], []
        rec_bytes = 8 * (1 + nk * nth)
        while True:
            buf = f.read(rec_bytes)
            if len(buf) < rec_bytes: break
            arr = np.frombuffer(buf, dtype=np.float64)
            times.append(arr[0])
            mats.append(arr[1:].reshape(nk, nth))
    return kgrid, gl_x, gl_w, np.array(times), np.array(mats)

def gw_spectrum_from_Tplus(kgrid, gl_w, times, Tp, t_start=1.0, t_end=None):
    """dE_GW / d ln k = (G / pi) * k^3 * int_{-1}^1 d(cos th) |int dt e^{i k t} T_+(k,th,t)|^2
    Note even-z symmetry => int_{-1}^1 = 2 * int_0^1. Drop G factor (report dimensionless ratio)."""
    if t_end is not None:
        m = (times >= t_start) & (times <= t_end)
    else:
        m = times >= t_start
    t = times[m]
    M = Tp[m] # (Nt, NK, NTH)
    # Apply gentle half-Hann window at very end? No, report both raw and cosine-tapered!
    nt = len(t)
    win = np.ones(nt)
    n_tap = max(2, nt // 10)
    win[-n_tap:] = 0.5 * (1.0 + np.cos(np.pi * np.arange(n_tap) / (n_tap - 1)))
    spec_raw = np.zeros(len(kgrid))
    spec_win = np.zeros(len(kgrid))
    for ik, k in enumerate(kgrid):
        phase = np.exp(1j * k * t)[:, None]
        I_raw = np.trapezoid(M[:, ik, :] * phase, t, axis=0)
        I_win = np.trapezoid(M[:, ik, :] * phase * win[:, None], t, axis=0)
        # 2 * int_0^1 d(cos th) |I|^2 (factor 2 for [-1,1])
        spec_raw[ik] = (2.0 / np.pi) * k**3 * np.sum(gl_w * np.abs(I_raw)**2)
        spec_win[ik] = (2.0 / np.pi) * k**3 * np.sum(gl_w * np.abs(I_win)**2)
    return spec_raw, spec_win

def radial_model_Tplus_2bubble(kgrid, gl_x, times, R_t, I_t):
    """Exact axisymmetric T_+(k, theta, t) of two thin spherical shells centered at (0, +-1)
    with radius R(t) and integrated radial stress I_rr(t) = int r^2 T_rr dr,
    ZEROED inside the overlap region (z < 0, i.e., cos(psi) < -1/R, envelope approximation).
    For ANY spherically symmetric shell at (0, z0), shifting origin multiplies by
    exp(-i k z0 cos th); its T_+ around its own center is ZERO!
    So cutting out the overlap cap (keeping only z >= 0, u_lo = -1/R) creates non-zero T_+.
    """
    nt = len(times)
    nk = len(kgrid)
    nth = len(gl_x)
    # Quadrature over polar angle psi on bubble 1 (z = 1 + R cos psi >= 0 => cos psi >= -1/R)
    psi_u, psi_w = np.polynomial.legendre.leggauss(256)
    Tp_env = np.zeros((nt, nk, nth))
    sinT = np.sqrt(1.0 - gl_x**2)
    for it_t, (t, R, Irr) in enumerate(zip(times, R_t, I_t)):
        if R <= 1.0:
            continue
        # Only uncollided cap: z >= 0 => u = cos(psi) in [-1/R, 1]
        u_lo = -1.0 / R
        u = 0.5 * (1.0 - u_lo) * psi_u + 0.5 * (1.0 + u_lo)
        du_w = 0.5 * (1.0 - u_lo) * psi_w
        su = np.sqrt(np.maximum(0.0, 1.0 - u**2))
        r = R * su
        z = 1.0 + R * u
        # On a sphere, vr = v*su, vz = v*u, and integral of w*g^2*v^2 r dr dz = I_rr * d(-cos psi) = I_rr * du!
        # Wait: verify measure! dV = 2*pi * r^2 dr du = 2*pi * (r^2 dr) du.
        # In compute_Tplus: 2*pi * int r dr dz w*g^2 = 2*pi * int (r^2 dr) * (du/r)... no! r dr dz = r^2 sin(psi) dr dpsi = r^2 dr du!
        # So int_{shell} r^2 dr w*g^2*v^2 = I_rr(t)!
        # Exact T_+ for BOTH bubbles (2*cos(k*z*cos th) and 2*sin(k*z*cos th)):
        for it, (ct, st) in enumerate(zip(gl_x, sinT)):
            c0 = st*st * (u*u - 0.5*su*su)
            c1 = 2.0 * st * ct * (su * u)
            c2 = -0.5 * (1.0 + ct*ct) * (su*su)
            for ik, k in enumerate(kgrid):
                kr = k * r * st
                kz = k * z * ct
                val = (c0 * j0(kr) * np.cos(kz)
                     + c1 * j1(kr) * np.sin(kz)
                     + c2 * jv(2, kr) * np.cos(kz))
                Tp_env[it_t, ik, it] = 2.0 * np.pi * Irr * np.sum(du_w * val)
    return Tp_env

def radial_model_2208_2bubble(kgrid, gl_x, times, R_amb, I_amb, R_post_tab=None, I_post_tab=None, tau_tab=None):
    """Exact 2-bubble LV23 (2208.11697) radial model:
    On bubble 1 centered at (0, +1), a ray at angle psi (u = cos psi) hits the z=0
    collision plane at Rc(u) = -1/u (for u < 0). For t < Rc(u), it carries the
    uncollided shell (R_amb(t), I_amb(t)). For t >= Rc(u), it carries the collided
    shell rescaled to Rc(u): tau = 1 + (t - Rc)/Rc, R = Rc * R_post(tau), I = I_amb(Rc) * I_post(tau).
    NOTE: If post==amb, T_+=0 identically by sphere symmetry! So any non-zero T_+
    measures the difference between collided and uncollided caps (e.g. wake or xi=3 decay)."""
    nt, nk, nth = len(times), len(kgrid), len(gl_x)
    u_nodes, u_w = np.polynomial.legendre.leggauss(256)
    sinT = np.sqrt(1.0 - gl_x**2)
    Tp = np.zeros((nt, nk, nth))
    for it_t, t in enumerate(times):
        Ra = np.interp(t, times, R_amb)
        Ia = np.interp(t, times, I_amb)
        if Ra <= 1.0:
            continue
        # Only collided cap u in [-1, -1/Ra] differs from ambient sphere!
        u_hi = -1.0 / Ra
        u = 0.5 * (u_hi - (-1.0)) * u_nodes + 0.5 * (u_hi + (-1.0))
        du_w = 0.5 * (u_hi - (-1.0)) * u_w
        su = np.sqrt(np.maximum(0.0, 1.0 - u**2))
        Rc = -1.0 / u
        tau = 1.0 + (t - Rc) / Rc
        if tau_tab is not None:
            Rp = Rc * np.interp(tau, tau_tab, R_post_tab)
            Ip = np.interp(Rc, R_amb, I_amb) * np.interp(tau, tau_tab, I_post_tab)
        else:
            Rp = Rc
            Ip = np.zeros_like(Rc)
        # Difference (post - uncollided_sphere) over collided cap (since full uncollided sphere = 0!)
        for it, (ct, st) in enumerate(zip(gl_x, sinT)):
            c0 = st*st * (u*u - 0.5*su*su)
            c1 = 2.0 * st * ct * (su * u)
            c2 = -0.5 * (1.0 + ct*ct) * (su*su)
            ra_arr, za_arr = Ra * su, 1.0 + Ra * u
            rp_arr, zp_arr = Rp * su, 1.0 + Rp * u
            for ik, k in enumerate(kgrid):
                val_a = (c0*j0(k*ra_arr*st)*np.cos(k*za_arr*ct)
                       + c1*j1(k*ra_arr*st)*np.sin(k*za_arr*ct)
                       + c2*jv(2, k*ra_arr*st)*np.cos(k*za_arr*ct))
                val_p = (c0*j0(k*rp_arr*st)*np.cos(k*zp_arr*ct)
                       + c1*j1(k*rp_arr*st)*np.sin(k*zp_arr*ct)
                       + c2*jv(2, k*rp_arr*st)*np.cos(k*zp_arr*ct))
                Tp[it_t, ik, it] = 2.0 * np.pi * np.sum(du_w * (Ip * val_p - Ia * val_a))
    return Tp

def export_stress_table(ts_path, out_path):
    """Convert hydro1d .ts.dat to (tau, R_hat, I_hat) for mc_gw table mode."""
    hdr, d = load_ts(ts_path)
    t = d[:, 0]
    r_cent = d[:, 8]
    I_rr = d[:, 7]
    # Normalize to t=1.0 (R_c = 1.0)
    tau = t / t[0]
    Rhat = r_cent / r_cent[0]
    Ihat = I_rr / I_rr[0]
    # Ensure monotone Rhat for tail estimation
    with open(out_path, 'w') as f:
        f.write(f"# from {os.path.basename(ts_path)} alpha={hdr.get('alpha')} gw={hdr.get('gamma_w')} cs2={hdr.get('cs2')}\n")
        f.write("# tau R_hat I_hat\n")
        for a, b, c in zip(tau, Rhat, Ihat):
            f.write(f"{a:.8f} {b:.8f} {c:.8f}\n")
    return out_path

if __name__ == "__main__":
    print("analyze_all.py loaded as library; run run_analysis.py to build all tables/plots.")
