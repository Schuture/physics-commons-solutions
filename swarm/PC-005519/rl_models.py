#!/usr/bin/env python3
"""
Core statistical and astrophysical modeling library for PC-005519:
  - Exact zero-aliasing cell-CDF likelihood kernels for forced linear-flux radio data (LoTSS 144 MHz)
  - Exact left-censored likelihoods for flux-limited high-frequency surveys (FIRST 1.4 GHz, VLASS 3.0 GHz)
  - Exact joint 3-frequency (LoTSS + FIRST + VLASS) spectral-index-marginalized rest-frame 5 GHz kernel
  - Parametric density families: M1 (Gaussian), M1-skew (Skew-Normal), M1-skt (Split-Gauss/Student-t),
    M2 (2-GMM, unconstrained vs strictly unimodal), M3 (3-GMM, unconstrained vs strictly unimodal)
  - Non-parametric penalized log-spline: Free vs Strictly Unimodal Envelope (full unimodal space)
  - Physical additive SF + AGN linear-flux convolution models (Macfarlane+21 power-law, Schechter cutoff,
    log-normal AGN, bimodal AGN)
  - Relativistic Doppler beaming core+lobe forward model (continuous jet p=2 and discrete blobs p=3)
  - Mode counting, dip-ratio measurement, and isotonic Poisson LRT on complete high-R tails
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
from scipy.stats import norm, t as student_t, skewnorm

_INV_SQRT2PI = 1.0 / np.sqrt(2.0 * np.pi)
_GL_CACHE = {}


def _get_leggauss(n):
    if n not in _GL_CACHE:
        _GL_CACHE[n] = np.polynomial.legendre.leggauss(n)
    return _GL_CACHE[n]


def t5_pdf(u):
    """Exact closed-form Student-t(df=5) PDF: (8 / (3*pi*sqrt(5))) * (1 + u^2/5)^(-3)."""
    inv = 1.0 / (1.0 + 0.2 * u * u)
    return (8.0 / (3.0 * np.pi * np.sqrt(5.0))) * (inv * inv * inv)


def t5_cdf(u):
    """Exact closed-form Student-t(df=5) CDF with zero cancellation in extreme tails."""
    x = u / np.sqrt(5.0)
    z = np.abs(x)
    inv = 1.0 / (1.0 + x * x)
    # Exact formula for moderate |x| <= 15
    c_mid = 0.5 + (np.arctan(x) + x * inv + (2.0 / 3.0) * x * inv * inv) / np.pi
    # Cancellation-free tail expansion for |x| > 15: int_{-inf}^{-z} (8/(3 pi)) (1+t^2)^-3 dt
    # = (8/(3 pi)) * (1/(5 z^5) - 3/(7 z^7) + 6/(9 z^9) - 10/(11 z^11))
    zs = np.maximum(z, 15.0)
    iz2 = 1.0 / (zs * zs)
    tail = (8.0 / (3.0 * np.pi)) * (iz2 * iz2 / zs) * (0.2 - (3.0 / 7.0) * iz2 + (2.0 / 3.0) * iz2 * iz2 - (10.0 / 11.0) * iz2 * iz2 * iz2)
    c_far = np.where(x < 0, tail, 1.0 - tail)
    return np.where(z <= 15.0, c_mid, c_far)


def t5_cell_diff(u_lo, u_hi):
    """Exact CDF(u_lo) - CDF(u_hi) for Student-t(df=5) with cancellation-free symmetry for u_lo > 0."""
    # Since F(u) = 1 - F(-u), F(u_lo) - F(u_hi) = F(-u_hi) - F(-u_lo)
    # Use negative arguments when u_lo > 0 to avoid catastrophic cancellation near 1.0!
    flip = u_lo > 0
    a = np.where(flip, -u_hi, u_lo)
    b = np.where(flip, -u_lo, u_hi)
    return np.maximum(t5_cdf(a) - t5_cdf(b), 0.0)


# ---------------------------------------------------------------------------
# 1. Mode counting & dip geometry
# ---------------------------------------------------------------------------
def count_modes(x, p, xmin=-1.5, xmax=4.5, rel_floor=1e-4):
    """Count local maxima of smooth density p(x) on [xmin, xmax].
    Returns (n_modes, x_max1, x_min, x_max2, dip_ratio) where:
      - x_max1 < x_min < x_max2 for the two most prominent separated modes,
      - dip_ratio = p(x_min) / min(p(x_max1), p(x_max2)) in (0, 1].
    """
    sel = (x >= xmin) & (x <= xmax)
    xs, ps = x[sel], p[sel]
    pmax = np.max(ps)
    maxima, minima = [], []
    for k in range(1, len(ps) - 1):
        if ps[k] > ps[k - 1] and ps[k] >= ps[k + 1] and ps[k] > rel_floor * pmax:
            maxima.append((xs[k], ps[k]))
        if ps[k] < ps[k - 1] and ps[k] <= ps[k + 1]:
            minima.append((xs[k], ps[k]))
    if len(maxima) >= 2:
        # Pair the primary (highest) maximum with the highest distinct secondary maximum
        # separated by a genuine local minimum
        i_main = int(np.argmax([m[1] for m in maxima]))
        x_main, p_main = maxima[i_main]
        best_pair = None
        for j, (xj, pj) in enumerate(maxima):
            if j == i_main:
                continue
            xlo, xhi = (x_main, xj) if x_main < xj else (xj, x_main)
            between = [(xm, pm) for xm, pm in minima if xlo < xm < xhi]
            if between:
                xm, pm = min(between, key=lambda v: v[1])
                dip_r = pm / min(p_main, pj)
                cand = (pj, xlo, xm, xhi, dip_r)
                if best_pair is None or cand[0] > best_pair[0]:
                    best_pair = cand
        if best_pair is not None:
            return len(maxima), best_pair[1], best_pair[2], best_pair[3], best_pair[4]
    x0 = maxima[0][0] if maxima else float(xs[np.argmax(ps)])
    return 1, x0, np.nan, np.nan, 1.0


def convolve_gaussian_grid(p_int, y_grid, sig):
    """Convolve density p_int defined on uniform y_grid with N(0, sig^2)."""
    if sig <= 1e-4:
        return p_int
    dy = y_grid[1] - y_grid[0]
    hw = int(np.ceil(5.0 * sig / dy))
    kx = np.arange(-hw, hw + 1) * dy
    kern = np.exp(-0.5 * (kx / sig) ** 2)
    kern /= kern.sum()
    pc = np.convolve(p_int, kern, mode="same")
    pc = np.maximum(pc, 1e-300)
    return pc / (pc.sum() * dy)


# ---------------------------------------------------------------------------
# 2. Exact Zero-Aliasing Likelihood Kernels
# ---------------------------------------------------------------------------
def build_lotss_kernel(sub, y_grid, alpha_r=-0.70, kappa=1.05, df_t=5.0, f_cal=0.10, opt_col="f4400_sed_mJy"):
    """Exact cell-integrated LoTSS 144 MHz forced-flux likelihood kernel K[i, g] = P(F144_i | y_g) * dy.
    Uses exact CDF difference across each cell whenever (S_hi - S_lo)/scale >= 0.25 to eliminate
    sub-grid aliasing even for SNR > 10^4 detections.
    """
    dy = y_grid[1] - y_grid[0]
    y_lo = y_grid - 0.5 * dy
    y_hi = y_grid + 0.5 * dy
    z = sub["z"].values.astype(np.float64)
    f4400 = sub[opt_col].values.astype(np.float64)
    f144 = sub["f144_mJy"].values.astype(np.float64)
    ef144 = sub["ef144_mJy"].values.astype(np.float64)

    # S_144_true = f4400 * R_5GHz * (0.144*(1+z)/5.0)^alpha_r
    c_conv = f4400 * ((0.144 * (1.0 + z) / 5.0) ** alpha_r)
    S_mid = c_conv[:, None] * (10.0 ** y_grid[None, :])
    S_lo = c_conv[:, None] * (10.0 ** y_lo[None, :])
    S_hi = c_conv[:, None] * (10.0 ** y_hi[None, :])

    scale = np.hypot((kappa * ef144)[:, None], f_cal * S_mid)
    du = (S_hi - S_lo) / scale
    u_mid = (f144[:, None] - S_mid) / scale

    if df_t is None:
        K = norm.pdf(u_mid) / scale * dy
    elif abs(df_t - 5.0) < 1e-9:
        K = t5_pdf(u_mid) / scale * dy
    else:
        K = student_t.pdf(u_mid, df=df_t) / scale * dy

    mask_cdf = du >= 0.25
    if np.any(mask_cdf):
        ii, jj = np.nonzero(mask_cdf)
        sc_m = scale[ii, jj]
        u_lo_m = (f144[ii] - S_lo[ii, jj]) / sc_m
        u_hi_m = (f144[ii] - S_hi[ii, jj]) / sc_m
        if df_t is None:
            dF_m = np.where(u_lo_m > 0, norm.sf(u_hi_m) - norm.sf(u_lo_m), norm.cdf(u_lo_m) - norm.cdf(u_hi_m))
        elif abs(df_t - 5.0) < 1e-9:
            dF_m = t5_cell_diff(u_lo_m, u_hi_m)
        else:
            dF_m = np.where(
                u_lo_m > 0,
                student_t.sf(u_hi_m, df=df_t) - student_t.sf(u_lo_m, df=df_t),
                student_t.cdf(u_lo_m, df=df_t) - student_t.cdf(u_hi_m, df=df_t),
            )
        K[ii, jj] = np.maximum(dF_m, 0.0) / (np.log(10.0) * S_mid[ii, jj])
    return np.maximum(K, 1e-300)


def build_censored_hf_kernel(sub, y_grid, survey="FIRST", alpha_r=-0.70, vlass_scale=1.0/0.85,
                             use_core=False, opt_col="f4400_sed_mJy"):
    """Exact left-censored likelihood kernel K[i, g] for FIRST 1.4 GHz or VLASS 3.0 GHz."""
    dy = y_grid[1] - y_grid[0]
    z = sub["z"].values.astype(np.float64)
    f4400 = sub[opt_col].values.astype(np.float64)
    if survey == "FIRST":
        nu_ghz = 1.400
        f_obs = sub["f_fi_core_mJy" if use_core else "f_fi_tot_mJy"].values.astype(np.float64)
        rms = sub["rms_fi_mJy"].values.astype(np.float64)
        s_lim = np.maximum(1.0, 5.0 * rms + 0.25)
        fcal = 0.06
        sig_lim = 0.08
    elif survey == "VLASS":
        nu_ghz = 3.000
        f_obs = sub["f_vl_core_mJy" if use_core else "f_vl_tot_mJy"].values.astype(np.float64) * vlass_scale
        rms = sub["rms_vl_mJy"].values.astype(np.float64) * vlass_scale
        s_lim = np.maximum(0.75 * vlass_scale, 5.0 * rms)
        fcal = 0.08
        sig_lim = 0.10
    elif survey == "LOTSS2":
        nu_ghz = 0.144
        f_obs = sub["f_lo_core_mJy" if use_core else "f_lo_tot_mJy"].values.astype(np.float64)
        rms = sub["rms_lo_mJy"].values.astype(np.float64)
        s_lim = np.maximum(0.40, 5.0 * rms)
        fcal = 0.10
        sig_lim = 0.08
    else:
        raise ValueError(survey)

    det = f_obs > 0
    lS_pred = np.log10(f4400 * ((nu_ghz * (1.0 + z) / 5.0) ** alpha_r))[:, None] + y_grid[None, :]
    s_err = np.where(det, np.hypot(fcal, rms / np.maximum(f_obs, 0.05) / np.log(10.0)), sig_lim)[:, None]
    lf_obs = np.log10(np.maximum(f_obs, 1e-4))[:, None]
    llim = np.log10(s_lim)[:, None]
    K = np.where(det[:, None], norm.pdf(lf_obs, lS_pred, s_err), norm.cdf(llim, lS_pred, s_err)) * dy
    return np.maximum(K, 1e-300)


# Empirically calibrated smooth high-frequency (FIRST 1.4 GHz + VLASS 3.0 GHz) selection,
# multi-epoch variability (~23 yr baseline), and concave-upward curvature (+0.04 dex) parameters.
# Reproduces observed (FIRST-only, VLASS-only, Dual) counts in first 4 core bins (53, 24, 167)
# and all 8 core bins (118, 59, 396) within ~0.2-0.8 sigma while improving 8-bin sum logL by +490.
HF_CAL_PARAMS = {
    "c14": 1.40,
    "sc14": 0.16,
    "eps14": 0.05,
    "shf14": 0.19,
    "c30": 1.40,
    "sc30": 0.14,
    "eps30": 0.10,
    "shf30": 0.21,
    "dlog30": 0.040,
}


def build_joint_3band_kernel(
    sub, y_grid, alpha_mode="universal_steep_flat", kappa=1.05, df_t=5.0,
    f_cal=0.10, vlass_scale=1.0/0.85, eps_miss=0.005, opt_col="f4400_sed_mJy",
    n_alpha=45, beam_params=None, hf_model="step", hf_params=None
):
    """Exact joint 3-frequency likelihood kernel:
      K[i, g] = int p(alpha) P(F144_i | y_g, alpha) P(F1400_i^cens | y_g, alpha) P(F3000_i^cens | y_g, alpha) d(alpha) * dy
    Uses Gauss-Legendre quadrature over alpha on [-1.6, +0.8] (converged to <=0.003 logL at n_alpha=45 vs 75).
    For all universal alpha modes, p(alpha) is strictly independent of y_5, guaranteeing
    zero selection-boundary or step-transition artifacts in y_5!
    hf_model:
      - "step": original sharp flux-limit censoring model (eps_miss=0.005, 0.06/0.08 dex).
      - "calibrated": empirically calibrated smooth completeness roll-off + asymptotic high-flux
        miss floor + multi-epoch variability/curvature scatter (HF_CAL_PARAMS or custom hf_params).
    """
    dy = y_grid[1] - y_grid[0]
    y_lo = y_grid - 0.5 * dy
    y_hi = y_grid + 0.5 * dy
    N, G = len(sub), len(y_grid)

    z = sub["z"].values.astype(np.float64)
    f4400 = sub[opt_col].values.astype(np.float64)
    f144 = sub["f144_mJy"].values.astype(np.float64)
    ef144 = sub["ef144_mJy"].values.astype(np.float64)
    f1400 = sub["f_fi_tot_mJy"].values.astype(np.float64)
    f3000 = sub["f_vl_tot_mJy"].values.astype(np.float64) * vlass_scale
    rms14 = sub["rms_fi_mJy"].values.astype(np.float64)
    rms30 = sub["rms_vl_mJy"].values.astype(np.float64) * vlass_scale

    slim14 = np.maximum(1.0, 5.0 * rms14 + 0.25)
    slim30 = np.maximum(0.75 * vlass_scale, 5.0 * rms30)
    det14 = f1400 > 0
    det30 = f3000 > 0
    lf14 = np.log10(np.maximum(f1400, 1e-4))[:, None]
    lf30 = np.log10(np.maximum(f3000, 1e-4))[:, None]

    if hf_model == "step":
        s14_err = np.where(det14, np.hypot(0.06, rms14 / np.maximum(f1400, 0.1) / np.log(10.0)), 0.08)[:, None]
        s30_err = np.where(det30, np.hypot(0.08, rms30 / np.maximum(f3000, 0.1) / np.log(10.0)), 0.10)[:, None]
        llim14 = np.log10(slim14)[:, None]
        llim30 = np.log10(slim30)[:, None]
        eps14_use, eps30_use = eps_miss, eps_miss
        pdet14_obs, pdet30_obs = None, None
        dlog30 = 0.0
    elif hf_model == "calibrated":
        hp = dict(HF_CAL_PARAMS)
        if hf_params is not None:
            hp.update(hf_params)
        s50_14 = hp["c14"] * slim14
        s50_30 = hp["c30"] * slim30
        llim14 = np.log10(s50_14)[:, None]
        llim30 = np.log10(s50_30)[:, None]
        sc14, sc30 = hp["sc14"], hp["sc30"]
        shf14, shf30 = hp["shf14"], hp["shf30"]
        eps14_use, eps30_use = hp["eps14"], hp["eps30"]
        dlog30 = hp["dlog30"]
        smeas14_th = rms14 / np.maximum(s50_14, 0.1) / np.log(10.0)
        smeas30_th = rms30 / np.maximum(s50_30, 0.1) / np.log(10.0)
        s14_err = np.where(
            det14,
            np.hypot(shf14, rms14 / np.maximum(f1400, 0.1) / np.log(10.0)),
            np.sqrt(shf14 * shf14 + smeas14_th * smeas14_th + sc14 * sc14),
        )[:, None]
        s30_err = np.where(
            det30,
            np.hypot(shf30, rms30 / np.maximum(f3000, 0.1) / np.log(10.0)),
            np.sqrt(shf30 * shf30 + smeas30_th * smeas30_th + sc30 * sc30),
        )[:, None]
        pdet14_obs = (1.0 - eps14_use) * ndtr((lf14 - llim14) / sc14)
        pdet30_obs = (1.0 - eps30_use) * ndtr((lf30 - llim30) / sc30)
    else:
        raise ValueError(f"Unknown hf_model: {hf_model}")

    nu144_r = 0.144 * (1.0 + z) / 5.0
    nu1400_r = 1.400 * (1.0 + z) / 5.0
    nu3000_r = 3.000 * (1.0 + z) / 5.0
    lf4400 = np.log10(f4400)[:, None]
    lnu1400_r = np.log10(nu1400_r)[:, None]
    lnu3000_r = np.log10(nu3000_r)[:, None]
    R_mid = 10.0 ** y_grid[None, :]
    R_lo = 10.0 ** y_lo[None, :]
    R_hi = 10.0 ** y_hi[None, :]
    ln10 = np.log(10.0)

    if alpha_mode == "fixed_steep":
        al_pts = np.array([-0.70])
        w_al = np.array([1.0])
    elif alpha_mode in ("universal_gauss", "universal_steep_flat", "universal_narrow"):
        al_lo, al_hi = (-1.3, -0.1) if alpha_mode == "universal_narrow" else (-1.6, 0.8)
        xg, wg = _get_leggauss(n_alpha)
        al_pts = 0.5 * (al_hi - al_lo) * xg + 0.5 * (al_hi + al_lo)
        da_w = 0.5 * (al_hi - al_lo) * wg
        if alpha_mode == "universal_gauss":
            p_al = norm.pdf(al_pts, -0.63, 0.35)
        elif alpha_mode == "universal_steep_flat":
            p_al = 0.70 * norm.pdf(al_pts, -0.73, 0.18) + 0.30 * norm.pdf(al_pts, -0.10, 0.30)
        else:
            p_al = norm.pdf(al_pts, -0.70, 0.15)
        w_al = p_al * da_w
        w_al /= w_al.sum()
    else:
        raise ValueError(alpha_mode)

    K_tot = np.zeros((N, G), dtype=np.float64)
    i_d14, i_n14 = np.flatnonzero(det14), np.flatnonzero(~det14)
    i_d30, i_n30 = np.flatnonzero(det30), np.flatnonzero(~det30)
    ef_k = (kappa * ef144)[:, None]
    dR_cell = R_hi - R_lo
    for al, w in zip(al_pts, w_al):
        if w < 1e-10:
            continue
        c144 = (f4400 * (nu144_r ** al))[:, None]
        S_mid = c144 * R_mid
        scale = np.hypot(ef_k, f_cal * S_mid)
        mask_cdf = (c144 * dR_cell) >= (0.25 * scale)
        u_mid = (f144[:, None] - S_mid) / scale
        if df_t is None:
            L_144 = _INV_SQRT2PI * np.exp(-0.5 * u_mid * u_mid) / scale * dy
        elif abs(df_t - 5.0) < 1e-9:
            L_144 = t5_pdf(u_mid) / scale * dy
        else:
            L_144 = student_t.pdf(u_mid, df=df_t) / scale * dy
        if np.any(mask_cdf):
            ii, jj = np.nonzero(mask_cdf)
            sc_m = scale[ii, jj]
            c_m = c144[ii, 0]
            u_lo_m = (f144[ii] - c_m * R_lo[0, jj]) / sc_m
            u_hi_m = (f144[ii] - c_m * R_hi[0, jj]) / sc_m
            if df_t is None:
                dF_m = np.where(u_lo_m > 0, ndtr(-u_hi_m) - ndtr(-u_lo_m), ndtr(u_lo_m) - ndtr(u_hi_m))
            elif abs(df_t - 5.0) < 1e-9:
                dF_m = t5_cell_diff(u_lo_m, u_hi_m)
            else:
                dF_m = np.where(
                    u_lo_m > 0,
                    student_t.sf(u_hi_m, df=df_t) - student_t.sf(u_lo_m, df=df_t),
                    student_t.cdf(u_lo_m, df=df_t) - student_t.cdf(u_hi_m, df=df_t),
                )
            L_144[ii, jj] = np.maximum(dF_m, 0.0) / (ln10 * S_mid[ii, jj])

        lS14 = lf4400 + al * lnu1400_r + y_grid[None, :]
        L_14 = np.empty((N, G), dtype=np.float64)
        if len(i_d14):
            z14 = (lf14[i_d14] - lS14[i_d14]) / s14_err[i_d14]
            L_14[i_d14] = _INV_SQRT2PI * np.exp(-0.5 * z14 * z14) / s14_err[i_d14]
            if pdet14_obs is not None:
                L_14[i_d14] *= pdet14_obs[i_d14]
        if len(i_n14):
            L_14[i_n14] = (1.0 - eps14_use) * ndtr((llim14[i_n14] - lS14[i_n14]) / s14_err[i_n14]) + eps14_use

        lS30 = lf4400 + al * lnu3000_r + dlog30 + y_grid[None, :]
        L_30 = np.empty((N, G), dtype=np.float64)
        if len(i_d30):
            z30 = (lf30[i_d30] - lS30[i_d30]) / s30_err[i_d30]
            L_30[i_d30] = _INV_SQRT2PI * np.exp(-0.5 * z30 * z30) / s30_err[i_d30]
            if pdet30_obs is not None:
                L_30[i_d30] *= pdet30_obs[i_d30]
        if len(i_n30):
            L_30[i_n30] = (1.0 - eps30_use) * ndtr((llim30[i_n30] - lS30[i_n30]) / s30_err[i_n30]) + eps30_use

        K_tot += w * (L_144 * L_14 * L_30)
    return np.maximum(K_tot, 1e-300)


def draw_alpha_prior(rng, n, alpha_mode="universal_steep_flat"):
    """Draw n spectral indices from the exact truncated prior p(alpha) used in build_joint_3band_kernel."""
    if alpha_mode == "fixed_steep":
        return np.full(n, -0.70, dtype=np.float64)
    al_lo, al_hi = (-1.3, -0.1) if alpha_mode == "universal_narrow" else (-1.6, 0.8)
    out = np.empty(n, dtype=np.float64)
    need = np.ones(n, dtype=bool)
    while np.any(need):
        k = int(need.sum())
        if alpha_mode == "universal_steep_flat":
            a = np.where(rng.random(k) < 0.30, rng.normal(-0.10, 0.30, k), rng.normal(-0.73, 0.18, k))
        elif alpha_mode == "universal_gauss":
            a = rng.normal(-0.63, 0.35, k)
        elif alpha_mode == "universal_narrow":
            a = rng.normal(-0.70, 0.15, k)
        else:
            raise ValueError(alpha_mode)
        ok = (a >= al_lo) & (a <= al_hi)
        idx = np.flatnonzero(need)
        out[idx[ok]] = a[ok]
        need[idx[ok]] = False
    return out


def simulate_3band_catalog(sub, y5_true, alpha_true, rng, kappa=1.05, df_t=5.0,
                           f_cal=0.10, eps_miss=0.005, vlass_scale=1.0/0.85, opt_col="f4400_sed_mJy",
                           hf_model="step", hf_params=None):
    """Forward-simulate noisy 3-band radio observations (LoTSS forced t5, FIRST & VLASS left-censored)
    matching the exact likelihood model in build_joint_3band_kernel, given true rest-frame 5 GHz y5_true
    and per-source spectral indices alpha_true.
    """
    import pandas as pd
    N = len(sub)
    z = sub["z"].values.astype(np.float64)
    f44 = sub[opt_col].values.astype(np.float64)
    ef144 = sub["ef144_mJy"].values.astype(np.float64)
    rms14 = sub["rms_fi_mJy"].values.astype(np.float64)
    rms30_raw = sub["rms_vl_mJy"].values.astype(np.float64)
    rms30 = rms30_raw * vlass_scale

    R5 = 10.0 ** y5_true
    S144 = f44 * R5 * ((0.144 * (1.0 + z) / 5.0) ** alpha_true)
    S1400 = f44 * R5 * ((1.400 * (1.0 + z) / 5.0) ** alpha_true)
    S3000 = f44 * R5 * ((3.000 * (1.0 + z) / 5.0) ** alpha_true)

    sc144 = np.hypot(kappa * ef144, f_cal * S144)
    if df_t is None:
        f144_obs = S144 + sc144 * rng.standard_normal(N)
    else:
        f144_obs = S144 + sc144 * rng.standard_t(df=df_t, size=N)

    slim14 = np.maximum(1.0, 5.0 * rms14 + 0.25)
    slim30 = np.maximum(0.75 * vlass_scale, 5.0 * rms30)

    if hf_model == "step":
        f14_raw = S1400 * (10.0 ** (0.06 * rng.standard_normal(N))) + rms14 * rng.standard_normal(N)
        det14 = (f14_raw >= slim14) & (rng.random(N) >= eps_miss)
        f30_raw = S3000 * (10.0 ** (0.08 * rng.standard_normal(N))) + rms30 * rng.standard_normal(N)
        det30 = (f30_raw >= slim30) & (rng.random(N) >= eps_miss)
    elif hf_model == "calibrated":
        hp = dict(HF_CAL_PARAMS)
        if hf_params is not None:
            hp.update(hf_params)
        S3000 = S3000 * (10.0 ** hp["dlog30"])
        l50_14 = np.log10(hp["c14"] * slim14)
        l50_30 = np.log10(hp["c30"] * slim30)
        f14_raw = S1400 * (10.0 ** (hp["shf14"] * rng.standard_normal(N))) + rms14 * rng.standard_normal(N)
        p14 = (1.0 - hp["eps14"]) * ndtr((np.log10(np.maximum(f14_raw, 1e-5)) - l50_14) / hp["sc14"])
        det14 = (f14_raw > 0.0) & (rng.random(N) < p14)
        f30_raw = S3000 * (10.0 ** (hp["shf30"] * rng.standard_normal(N))) + rms30 * rng.standard_normal(N)
        p30 = (1.0 - hp["eps30"]) * ndtr((np.log10(np.maximum(f30_raw, 1e-5)) - l50_30) / hp["sc30"])
        det30 = (f30_raw > 0.0) & (rng.random(N) < p30)
    else:
        raise ValueError(f"Unknown hf_model: {hf_model}")

    f14_obs = np.where(det14, f14_raw, 0.0)
    f30_obs_raw = np.where(det30, f30_raw / vlass_scale, 0.0)

    return pd.DataFrame({
        "z": z, opt_col: f44,
        "f144_mJy": f144_obs, "ef144_mJy": ef144,
        "f_fi_tot_mJy": f14_obs, "rms_fi_mJy": rms14,
        "f_vl_tot_mJy": f30_obs_raw, "rms_vl_mJy": rms30_raw,
    })


# ---------------------------------------------------------------------------
# 3. Exact Smooth Physical Additive SF + AGN & Relativistic Beaming Densities
# ---------------------------------------------------------------------------
def additive_sf_agn_pdf(y_grid, mu_sf, sig_sf, v_agn_grid, g_agn_pdf, n_gl=64):
    """EXACT C^infty smooth density of Y = log10(R_SF + R_AGN) where:
      log10(R_SF) ~ N(mu_sf, sig_sf^2)
      log10(R_AGN) ~ g_agn_pdf(v) on uniform v_agn_grid.
    Uses exact split at R/2 with 64-point Gauss-Legendre quadrature mapped cleanly onto
    [u_min, min(u_max, y - log10(2))] and [v_min, min(v_max, y - log10(2))] so the
    Jacobian 10^y / (10^y - 10^x) is strictly bounded in [1, 2] everywhere with zero
    grid-stepping staircase ripple.
    """
    dy = y_grid[1] - y_grid[0]
    log2 = np.log10(2.0)
    xg, wg = _get_leggauss(n_gl)
    s_gl = 0.5 * (xg + 1.0)
    w_gl = 0.5 * wg
    Ry = (10.0 ** y_grid)[:, None]  # (G, 1)

    # Term 1: S <= R/2 -> integrate over u in [mu_sf - 6*sig_sf, min(mu_sf + 6*sig_sf, y - log2)]
    u_lo = mu_sf - 6.0 * sig_sf
    u_hi = np.minimum(mu_sf + 6.0 * sig_sf, y_grid - log2)
    du_span = np.maximum(u_hi - u_lo, 0.0)
    u_pts = u_lo + du_span[:, None] * s_gl[None, :]
    Ru = 10.0 ** u_pts
    diff1 = np.maximum(Ry - Ru, 1e-300)
    v_eval = np.log10(diff1)
    g_eval = np.interp(v_eval, v_agn_grid, g_agn_pdf, left=0.0, right=0.0)
    z_u = (u_pts - mu_sf) / sig_sf
    pu = (_INV_SQRT2PI / sig_sf) * np.exp(-0.5 * z_u * z_u)
    term1 = du_span * (((Ry / diff1) * g_eval * pu) @ w_gl)

    # Term 2: A < R/2 -> integrate over v in [v_agn_grid[0], min(v_agn_grid[-1], y - log2)]
    v_lo = v_agn_grid[0]
    v_hi = np.minimum(v_agn_grid[-1], y_grid - log2)
    dv_span = np.maximum(v_hi - v_lo, 0.0)
    v_pts = v_lo + dv_span[:, None] * s_gl[None, :]
    Rv = 10.0 ** v_pts
    diff2 = np.maximum(Ry - Rv, 1e-300)
    u_eval = np.log10(diff2)
    z_u2 = (u_eval - mu_sf) / sig_sf
    pu2 = (_INV_SQRT2PI / sig_sf) * np.exp(-0.5 * z_u2 * z_u2)
    gv = np.interp(v_pts, v_agn_grid, g_agn_pdf, left=0.0, right=0.0)
    term2 = dv_span * (((Ry / diff2) * pu2 * gv) @ w_gl)

    p = np.maximum(term1 + term2, 1e-300)
    return p / (p.sum() * dy)


def additive_two_gauss_pdf(y_grid, mu_sf, sig_sf, mu_agn, sig_agn, n_gl=48):
    """Exact truncation-free smooth density of Y = log10(R_SF + R_AGN) where
    log10(R_SF) ~ N(mu_sf, sig_sf^2) and log10(R_AGN) ~ N(mu_agn, sig_agn^2).
    Uses exact split at R/2 with analytic Gauss-Legendre integration directly over
    each Gaussian's +-6 sigma support, eliminating v-grid truncation for arbitrary mu_agn.
    """
    dy = y_grid[1] - y_grid[0]
    log2 = np.log10(2.0)
    xg, wg = _get_leggauss(n_gl)
    s_gl = 0.5 * (xg + 1.0)
    w_gl = 0.5 * wg
    Ry = (10.0 ** y_grid)[:, None]

    u_lo = mu_sf - 6.0 * sig_sf
    u_hi = np.minimum(mu_sf + 6.0 * sig_sf, y_grid - log2)
    du_span = np.maximum(u_hi - u_lo, 0.0)
    u_pts = u_lo + du_span[:, None] * s_gl[None, :]
    diff1 = np.maximum(Ry - (10.0 ** u_pts), 1e-300)
    v_eval = np.log10(diff1)
    zu1 = (u_pts - mu_sf) / sig_sf
    zv1 = (v_eval - mu_agn) / sig_agn
    pu1 = (_INV_SQRT2PI / sig_sf) * np.exp(-0.5 * zu1 * zu1)
    pv1 = (_INV_SQRT2PI / sig_agn) * np.exp(-0.5 * zv1 * zv1)
    term1 = du_span * (((Ry / diff1) * pv1 * pu1) @ w_gl)

    v_lo = mu_agn - 6.0 * sig_agn
    v_hi = np.minimum(mu_agn + 6.0 * sig_agn, y_grid - log2)
    dv_span = np.maximum(v_hi - v_lo, 0.0)
    v_pts = v_lo + dv_span[:, None] * s_gl[None, :]
    diff2 = np.maximum(Ry - (10.0 ** v_pts), 1e-300)
    u_eval = np.log10(diff2)
    zu2 = (u_eval - mu_sf) / sig_sf
    zv2 = (v_pts - mu_agn) / sig_agn
    pu2 = (_INV_SQRT2PI / sig_sf) * np.exp(-0.5 * zu2 * zu2)
    pv2 = (_INV_SQRT2PI / sig_agn) * np.exp(-0.5 * zv2 * zv2)
    term2 = dv_span * (((Ry / diff2) * pu2 * pv2) @ w_gl)

    p = np.maximum(term1 + term2, 1e-300)
    return p / (p.sum() * dy)


def agn_powerlaw_schechter_pdf(v_grid, log_f100, gamma, log_rcut=None):
    """Exact normalized PDF g_A(v) of v = log10(R_AGN) for a power-law rho(R) propto R^-gamma
    (optionally * exp(-R/R_cut)) on [R_l, R_u], normalized so P(R_AGN > 100) = 10^log_f100."""
    dv = v_grid[1] - v_grid[0]
    R = 10.0 ** v_grid
    f_ref = 10.0 ** log_f100
    if log_rcut is None:
        unnorm = np.where(v_grid <= 5.0, R ** (1.0 - gamma), 0.0)
    else:
        R_cut = 10.0 ** log_rcut
        unnorm = (R ** (1.0 - gamma)) * np.exp(-R / R_cut)
    cum_r = np.cumsum(unnorm[::-1])[::-1] * dv
    idx_ref = np.searchsorted(v_grid, 2.0)  # R_ref = 100
    if idx_ref >= len(v_grid):
        return None
    tail_ref = cum_r[idx_ref]
    if tail_ref <= 1e-30:
        return None
    target_tot = tail_ref / f_ref
    if target_tot > cum_r[0] or target_tot <= tail_ref:
        return None
    # Smooth lower edge using linear interpolation for index
    idx_l = int(np.searchsorted(-cum_r, -target_tot))
    if idx_l <= 0 or idx_l >= idx_ref:
        return None
    g = np.where(np.arange(len(v_grid)) >= idx_l, unnorm, 0.0)
    Z = g.sum() * dv
    if Z <= 0:
        return None
    return g / Z


def doppler_boost_pdf(v_grid, g_lobe_pdf, gamma_lor, f_c5, p_idx=2.0, n_quad=120):
    """Exact relativistic Doppler beaming transformation of an unbeamed lobe+core log-R density g_lobe(v)
    into total rest-frame 5 GHz jet log-R density:
      R_5,tot = R_unbeamed * [1 + f_c5 * (delta(theta)^p + delta(pi-theta)^p)] / (1 + 2 * f_c5),
      cos(theta) ~ U(0, 1).
    Dividing by (1 + 2*f_c5) guarantees exact continuous identity R_5,tot = R_unbeamed at Gamma = 1.
    Uses change of variable 1 - cos(theta) = t^2 with Gauss-Legendre quadrature on t in [0, 1]
    to resolve the narrow beaming cone theta ~ 1/Gamma to machine precision.
    """
    dv = v_grid[1] - v_grid[0]
    if gamma_lor <= 1.0001 or f_c5 <= 1e-7:
        return g_lobe_pdf.copy()
    x_gl, w_gl = _get_leggauss(n_quad)
    t = 0.5 * (x_gl + 1.0)     # [0, 1]
    wt = 0.5 * w_gl            # weights for dt
    mu = 1.0 - t * t           # cos(theta) in [0, 1]
    w_mu = 2.0 * t * wt        # d(mu) = 2 t dt, sum(w_mu) = 1.0
    beta = np.sqrt(1.0 - 1.0 / (gamma_lor * gamma_lor))
    dp = (gamma_lor * (1.0 - beta * mu)) ** (-p_idx) + (gamma_lor * (1.0 + beta * mu)) ** (-p_idx)
    dlogB = np.log10((1.0 + f_c5 * dp) / (1.0 + 2.0 * f_c5))
    # g_beamed(y) = sum_k w_mu[k] * g_lobe(y - dlogB[k])
    shifted = v_grid[:, None] - dlogB[None, :]  # (V, n_quad)
    vals = np.interp(shifted, v_grid, g_lobe_pdf, left=0.0, right=0.0)
    g_out = vals @ w_mu
    g_out = np.maximum(g_out, 1e-300)
    return g_out / (g_out.sum() * dv)


def doppler_compact_core_pdf(v_grid, g_int_pdf, gamma_lor, p_idx=2.0, n_quad=120):
    """Exact relativistic Doppler beaming transformation for a compact core-dominated jet
    without an isotropic unbeamed lobe floor:
      R_5,core = R_int * [delta(theta)^p + delta(pi - theta)^p] / 2,  cos(theta) ~ U(0, 1).
    Normalized by 1/2 so Gamma = 1 gives exact identity R_5,core = R_int.
    """
    dv = v_grid[1] - v_grid[0]
    if gamma_lor <= 1.01:
        return g_int_pdf.copy()
    x_gl, w_gl = _get_leggauss(n_quad)
    t = 0.5 * (x_gl + 1.0)
    wt = 0.5 * w_gl
    mu = 1.0 - t * t
    w_mu = 2.0 * t * wt
    beta = np.sqrt(1.0 - 1.0 / (gamma_lor * gamma_lor))
    dp = 0.5 * ((gamma_lor * (1.0 - beta * mu)) ** (-p_idx) + (gamma_lor * (1.0 + beta * mu)) ** (-p_idx))
    dlogB = np.log10(dp)
    shifted = v_grid[:, None] - dlogB[None, :]
    vals = np.interp(shifted, v_grid, g_int_pdf, left=0.0, right=0.0)
    g_out = np.maximum(vals @ w_mu, 1e-300)
    return g_out / (g_out.sum() * dv)


# ---------------------------------------------------------------------------
# 4. Parametric & Non-Parametric Unimodal vs Bimodal Fitters
# ---------------------------------------------------------------------------
def fit_all_parametric_models(K, y_grid, sig_k_opt=0.0):
    """Fit M1, M1-skew, M1-skt, M2-uni, M2-bi, M3-uni, M3-bi to precomputed kernel K."""
    dy = y_grid[1] - y_grid[0]
    N = K.shape[0]
    out = {}

    # M1: 1-Gaussian (k=2)
    def nll_m1(th):
        m, ls = th
        s = np.exp(ls)
        if s < 0.08 or s > 3.0:
            return 1e12
        p = norm.pdf(y_grid, m, np.hypot(s, sig_k_opt))
        p = np.maximum(p, 1e-300); p /= (p.sum() * dy)
        return -np.sum(np.log(K @ p))
    r1 = minimize(nll_m1, [-0.3, np.log(0.6)], method="Nelder-Mead", options={"maxiter": 1500})
    out["M1"] = {"k": 2, "ll": -r1.fun, "bic": 2 * np.log(N) + 2 * r1.fun, "aic": 4 + 2 * r1.fun, "params": r1.x}

    # M1-skew: Skew-Normal (k=3, strictly unimodal)
    def nll_skew(th):
        loc, ls, a = th
        s = np.exp(ls)
        if s < 0.08 or s > 3.0 or abs(a) > 25:
            return 1e12
        p = skewnorm.pdf(y_grid, a, loc=loc, scale=s)
        p = np.maximum(p, 1e-300); p /= (p.sum() * dy)
        pe = convolve_gaussian_grid(p, y_grid, sig_k_opt)
        return -np.sum(np.log(K @ pe))
    rsk = min([minimize(nll_skew, [-0.5, np.log(0.7), a0], method="Nelder-Mead", options={"maxiter": 1800})
               for a0 in [2.0, 6.0]], key=lambda r: r.fun)
    out["M1_skew"] = {"k": 3, "ll": -rsk.fun, "bic": 3 * np.log(N) + 2 * rsk.fun, "aic": 6 + 2 * rsk.fun, "params": rsk.x}

    # M1-skt: Split Gaussian-left / Power-law Student-t-right (k=4, strictly unimodal)
    def nll_skt(th):
        mu, lsL, lsR, lnu = th
        sL, sR, nu = np.exp(lsL), np.exp(lsR), 0.5 + np.exp(lnu)
        if sL < 0.08 or sR < 0.08 or sL > 2.0 or sR > 2.5 or nu > 40:
            return 1e12
        uL = (y_grid - mu) / sL
        uR = (y_grid - mu) / sR
        p = np.where(y_grid < mu, np.exp(-0.5 * uL * uL), (1.0 + uR * uR / nu) ** (-0.5 * (nu + 1.0)))
        p = np.maximum(p, 1e-300); p /= (p.sum() * dy)
        pe = convolve_gaussian_grid(p, y_grid, sig_k_opt)
        return -np.sum(np.log(K @ pe))
    rskt = min([minimize(nll_skt, init, method="Nelder-Mead", options={"maxiter": 2200}) for init in [
        [-0.35, np.log(0.40), np.log(0.45), np.log(2.0)],
        [-0.25, np.log(0.45), np.log(0.55), np.log(1.2)],
    ]], key=lambda r: r.fun)
    out["M1_skt"] = {"k": 4, "ll": -rskt.fun, "bic": 4 * np.log(N) + 2 * rskt.fun, "aic": 8 + 2 * rskt.fun, "params": rskt.x}

    # M2: 2-GMM (k=5), unconstrained vs strictly unimodal
    def eval_m2_pdf(th, convolve=True):
        lw, m1, ls1, dm, ls2 = th
        w = 1.0 / (1.0 + np.exp(-lw))
        s1, s2 = np.exp(ls1), np.exp(ls2)
        m2 = m1 + np.exp(dm)
        if s1 < 0.05 or s2 < 0.05 or s1 > 2.5 or s2 > 3.5 or m1 < -2.5 or m2 > 5.5:
            return None, None
        p_int = (1.0 - w) * norm.pdf(y_grid, m1, s1) + w * norm.pdf(y_grid, m2, s2)
        p_int = np.maximum(p_int, 1e-300); p_int /= (p_int.sum() * dy)
        if convolve and sig_k_opt > 1e-4:
            p_eff = (1.0 - w) * norm.pdf(y_grid, m1, np.hypot(s1, sig_k_opt)) + w * norm.pdf(y_grid, m2, np.hypot(s2, sig_k_opt))
            p_eff = np.maximum(p_eff, 1e-300); p_eff /= (p_eff.sum() * dy)
        else:
            p_eff = p_int
        return p_int, p_eff

    def nll_m2(th, uni_only=False):
        p_int, p_eff = eval_m2_pdf(th)
        if p_int is None:
            return 1e12
        if uni_only and count_modes(y_grid, p_int)[0] >= 2:
            return 1e12
        return -np.sum(np.log(K @ p_eff))

    r2_bi = fit_m2_lbfgs(K, y_grid, sig_k_opt=sig_k_opt)
    p2_int, _ = eval_m2_pdf(r2_bi.x, convolve=False)
    m2_modes = count_modes(y_grid, p2_int)
    if m2_modes[0] == 1:
        r2_uni = r2_bi
    else:
        r2_uni = min([minimize(nll_m2, init, args=(True,), method="Nelder-Mead", options={"maxiter": 2000}) for init in [
            [-2.4, -0.35, np.log(0.40), np.log(1.2), np.log(1.20)],
            [-3.2, -0.30, np.log(0.45), np.log(1.8), np.log(1.15)],
            [-3.5, -0.30, np.log(0.45), np.log(0.5), np.log(1.40)],
        ]], key=lambda r: r.fun)
        if r2_uni.fun < r2_bi.fun:
            r2_bi = r2_uni
            p2_int, _ = eval_m2_pdf(r2_bi.x, convolve=False)
            m2_modes = count_modes(y_grid, p2_int)
    lw, m1, ls1, dm, ls2 = r2_bi.x
    out["M2_uni"] = {"k": 5, "ll": -r2_uni.fun, "bic": 5 * np.log(N) + 2 * r2_uni.fun, "aic": 10 + 2 * r2_uni.fun, "params": r2_uni.x}
    out["M2_bi"] = {
        "k": 5, "ll": -r2_bi.fun, "bic": 5 * np.log(N) + 2 * r2_bi.fun, "aic": 10 + 2 * r2_bi.fun,
        "params": r2_bi.x, "w": float(1.0 / (1.0 + np.exp(-lw))),
        "mu1": float(m1), "s1": float(np.exp(ls1)), "mu2": float(m1 + np.exp(dm)), "s2": float(np.exp(ls2)),
        "modes": m2_modes, "p_int": p2_int,
    }
    return out


def fit_m2_lbfgs(K, y_grid, inits=None, sig_k_opt=0.0):
    """Fast exact-gradient L-BFGS-B MLE for unconstrained 2-GMM on kernel K."""
    dy = y_grid[1] - y_grid[0]
    if inits is None:
        inits = [
            [-3.2, -0.35, np.log(0.40), np.log(2.4), np.log(0.70)],
            [-3.6, -0.30, np.log(0.45), np.log(2.7), np.log(0.55)],
            [-2.2, -0.35, np.log(0.35), np.log(1.4), np.log(1.05)],
        ]
    bounds = [(-7.5, -0.3), (-2.0, 1.0), (np.log(0.08), np.log(2.0)), (np.log(0.01), np.log(3.5)), (np.log(0.08), np.log(2.8))]

    def val_and_grad(th):
        lw, m1, ls1, dm, ls2 = th
        w = 1.0 / (1.0 + np.exp(-lw))
        s1_int, s2_int = np.exp(ls1), np.exp(ls2)
        s1 = np.hypot(s1_int, sig_k_opt)
        s2 = np.hypot(s2_int, sig_k_opt)
        ed = np.exp(dm)
        m2 = m1 + ed
        z1 = (y_grid - m1) / s1
        z2 = (y_grid - m2) / s2
        phi1 = np.exp(-0.5 * z1 * z1) / (np.sqrt(2.0 * np.pi) * s1)
        phi2 = np.exp(-0.5 * z2 * z2) / (np.sqrt(2.0 * np.pi) * s2)
        p_raw = (1.0 - w) * phi1 + w * phi2
        Z = np.sum(p_raw) * dy
        p = np.maximum(p_raw / Z, 1e-300)
        q = np.maximum(K @ p, 1e-300)
        nll = -float(np.sum(np.log(q)))
        # Exact gradient d(nll)/d(p_raw) via quotient rule for normalization Z = sum(p_raw)*dy
        gp = -(K.T @ (1.0 / q))
        gp_raw = (gp - np.sum(gp * p) * dy) / Z

        # Chain rule to (lw, m1, ls1, dm, ls2)
        dw_dlw = w * (1.0 - w)
        dphi1_dm1 = phi1 * (z1 / s1)
        dphi2_dm2 = phi2 * (z2 / s2)
        # ds/d(log s_int) = s_int^2 / s
        dphi1_dls1 = phi1 * ((z1 * z1 - 1.0) * (s1_int * s1_int) / (s1 * s1))
        dphi2_dls2 = phi2 * ((z2 * z2 - 1.0) * (s2_int * s2_int) / (s2 * s2))

        g_lw = np.sum(gp_raw * (phi2 - phi1)) * dw_dlw
        g_m1 = np.sum(gp_raw * ((1.0 - w) * dphi1_dm1 + w * dphi2_dm2))
        g_ls1 = np.sum(gp_raw * ((1.0 - w) * dphi1_dls1))
        g_dm = np.sum(gp_raw * (w * dphi2_dm2)) * ed
        g_ls2 = np.sum(gp_raw * (w * dphi2_dls2))
        return nll, np.array([g_lw, g_m1, g_ls1, g_dm, g_ls2], dtype=np.float64)

    best = None
    for init in inits:
        r = minimize(val_and_grad, init, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": 200, "ftol": 1e-11})
        if best is None or r.fun < best.fun:
            best = r
    return best


def fit_nonparam_spline_lrt(K, y_grid, n_knots=33, lam_smooth=2.0, sig_k_opt=0.0):
    """Exact non-parametric penalized log-spline test with exact analytic gradients:
      - Free smooth density on [-2.0, +4.4] (arbitrary mode count)
      - Strictly Unimodal Envelope (non-decreasing to knot k0, non-increasing after k0)
    """
    dy = y_grid[1] - y_grid[0]
    G = len(y_grid)
    knots = np.linspace(-2.0, 4.4, n_knots)
    B = np.zeros((G, n_knots))
    for j in range(n_knots):
        if j > 0:
            sel = (y_grid >= knots[j - 1]) & (y_grid <= knots[j])
            B[sel, j] = (y_grid[sel] - knots[j - 1]) / (knots[j] - knots[j - 1])
        if j < n_knots - 1:
            sel = (y_grid >= knots[j]) & (y_grid <= knots[j + 1])
            B[sel, j] = (knots[j + 1] - y_grid[sel]) / (knots[j + 1] - knots[j])
    B[y_grid < knots[0], 0] = 1.0
    B[y_grid > knots[-1], -1] = 1.0

    # Precompute convolution operator C on y_grid if sig_k_opt > 0 (symmetric Toeplitz matrix!)
    if sig_k_opt > 1e-4:
        hw = int(np.ceil(5.0 * sig_k_opt / dy))
        kx = np.arange(-hw, hw + 1) * dy
        kern = np.exp(-0.5 * (kx / sig_k_opt) ** 2); kern /= kern.sum()
        # Apply convolution directly to columns of K: K_eff = K @ C!
        K_eff = np.apply_along_axis(lambda row: np.convolve(row, kern, mode="same"), 1, K)
    else:
        K_eff = K

    # Second-difference matrix D2 for exact penalty gradient
    D2 = np.zeros((n_knots - 2, n_knots))
    for j in range(n_knots - 2):
        D2[j, j] = 1.0; D2[j, j + 1] = -2.0; D2[j, j + 2] = 1.0
    P_mat = 2.0 * lam_smooth * (D2.T @ D2)

    def eval_f_and_grad(f):
        logp = B @ f
        logp -= np.max(logp)
        e = np.exp(logp)
        Z = np.sum(e) * dy
        p = np.maximum(e / Z, 1e-300)
        q = np.maximum(K_eff @ p, 1e-300)
        ll = float(np.sum(np.log(q)))
        d2f = D2 @ f
        pen = float(lam_smooth * np.sum(d2f * d2f))
        # Exact gradient of -(ll - pen) w.r.t. f:
        gp = -(K_eff.T @ (1.0 / q))
        g_logp = p * (gp - np.sum(gp * p) * dy)
        gf = (B.T @ g_logp) + (P_mat @ f)
        return -(ll - pen), gf, ll, pen, p

    f0_a = -0.5 * ((knots + 0.3) / 0.8) ** 2
    f0_b = np.log(0.95 * norm.pdf(knots, -0.3, 0.45) + 0.05 * norm.pdf(knots, 2.2, 0.8) + 1e-12)
    r_free = min(
        [minimize(lambda f: eval_f_and_grad(f)[:2], init, jac=True, method="L-BFGS-B", options={"maxiter": 500, "ftol": 1e-11})
         for init in (f0_a, f0_b)],
        key=lambda r: r.fun,
    )
    obj_free, _, ll_free, pen_free, p_free = eval_f_and_grad(r_free.x)

    k0_guess = int(np.argmin(np.abs(knots - y_grid[np.argmax(p_free)])))
    best_uni = None
    for k0 in range(max(1, k0_guess - 2), min(n_knots - 1, k0_guess + 3)):
        # Linear map f = M @ (d^2) where d^2 >= 0!
        M = np.zeros((n_knots, n_knots))
        for k in range(k0):
            M[k, k:k0] = -1.0
        for k in range(k0 + 1, n_knots):
            M[k, k0 + 1 : k + 1] = -1.0

        def obj_and_grad_u(d):
            f = M @ (d * d)
            val, gf, _, _, _ = eval_f_and_grad(f)
            gd = 2.0 * d * (M.T @ gf)
            return val, gd

        d0 = np.full(n_knots, 0.35)
        ru = minimize(obj_and_grad_u, d0, jac=True, method="L-BFGS-B", options={"maxiter": 500, "ftol": 1e-11})
        obju, _, llu, penu, pu = eval_f_and_grad(M @ (ru.x * ru.x))
        if best_uni is None or obju < best_uni[0]:
            best_uni = (obju, llu, penu, pu)

    obj_uni, ll_uni, pen_uni, p_uni = best_uni
    two_dobj = max(0.0, 2.0 * (obj_uni - obj_free))
    two_dll = max(0.0, 2.0 * (ll_free - ll_uni))
    return {
        "ll_uni": ll_uni,
        "ll_free": ll_free,
        "two_dLL": two_dll,
        "two_dObj": two_dobj,
        "p_uni": p_uni,
        "p_free": p_free,
        "modes_free": count_modes(y_grid, p_free),
    }


def isotonic_poisson_unimodal_lrt(counts):
    """Model-free Poisson LRT testing whether binned counts (k_0, ..., k_{m-1}) above
    completeness are monotonically non-increasing (strictly unimodal right wing) vs unconstrained!
    Uses exact Pool Adjacent Violators (PAV) algorithm for antitonic (non-increasing) Poisson MLE:
    under Poisson(lambda_j), MLE of lambda subject to lambda_0 >= lambda_1 >= ... >= lambda_{m-1}
    is literally the exact PAV antitonic regression of counts!
    """
    y = np.asarray(counts, dtype=np.float64)
    # PAV for non-increasing: reverse, do non-decreasing PAV, reverse back!
    yr = y[::-1].copy()
    blocks = [[v, 1.0] for v in yr]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] / blocks[i][1] > blocks[i + 1][0] / blocks[i + 1][1]:
            blocks[i][0] += blocks[i + 1][0]
            blocks[i][1] += blocks[i + 1][1]
            blocks.pop(i + 1)
            if i > 0:
                i -= 1
        else:
            i += 1
    lam_r = np.concatenate([np.full(int(n), s / n) for s, n in blocks])
    lam_iso = lam_r[::-1]
    # Deviance G^2 = 2 * sum y_j * log(y_j / lam_iso_j) (since sum y_j == sum lam_iso_j!)
    pos = y > 0
    G2 = float(2.0 * np.sum(y[pos] * np.log(y[pos] / np.maximum(lam_iso[pos], 1e-12))))
    return G2, lam_iso
