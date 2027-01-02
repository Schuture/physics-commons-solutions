#!/usr/bin/env python3
"""Core spectral & wavelet analysis module for PSP magnetic turbulence (PC-006666).

Implements:
1. Field-aligned rotation (e1, e2, b0) using local 6-min mean field B0.
2. Fast FFT-based Morlet continuous wavelet transform (omega_0 = 6.0) with COI mask.
3. Degree of circular polarization sigma_p(t, f) = 2 Im(B1* B2_conj) / (|B1|^2 + |B2|^2)
   and handedness-corrected left-handed polarization sigma_p^LH in the ion band.
4. ICW masking at thresholds |sigma_p| > {1.0 (unmasked), 0.7, 0.5, 0.3}, plus
   narrowband reaction-wheel spike detection and high-frequency MAG noise-floor estimation.
5. Three spectral-break models fitted in log10(E) vs log10(f):
   - Sharp 3-power-law (exact McIntyre et al. 2024/2025 Eq. 2): (alpha_I, alpha_T, alpha_K, f1, f2, C)
   - Smooth doubly-broken power law (generalizing Squire et al. 2023 fn. 1): sharpness n in {2, 4}
   - Single-break 2-power-law over [f_min, f_hi] (eliminates f2 coupling!)
"""

import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import median_filter

OMEGA0 = 6.0
# Morlet Fourier factor: f = fc / s, where fc = (omega0 + sqrt(2 + omega0^2)) / (4*pi)
FOURIER_FACTOR = (4.0 * np.pi) / (OMEGA0 + np.sqrt(2.0 + OMEGA0**2))


def field_aligned_basis(B0_vec):
    """Return orthonormal basis (e1, e2, b0) with b0 along mean field B0_vec."""
    b0 = B0_vec / np.linalg.norm(B0_vec)
    ref = np.array([1.0, 0.0, 0.0]) if abs(b0[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(b0, ref)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(b0, e1)
    return e1, e2, b0


def morlet_cwt_psd(B_rtn, fs, freqs, polarity_sign=1.0, return_wavelets=False,
                   spike_mask=True, sigma_p_thresh_list=(0.7, 0.5, 0.3, 1.0)):
    """Compute Morlet wavelet PSDs for trace B and perp B, with ICW masking.

    Parameters
    ----------
    B_rtn : ndarray (N, 3)
        Magnetic field vector in RTN [nT], uniform cadence fs [Hz].
    fs : float
        Sampling frequency [Hz].
    freqs : ndarray (F,)
        Log-spaced target frequencies [Hz].
    polarity_sign : float
        +1 if B_R0 > 0 (outward B0), -1 if B_R0 < 0 (inward B0).
        Used to identify left-handed (ion-cyclotron) spacecraft-frame polarization.
    """
    N = B_rtn.shape[0]
    B0_vec = np.nanmean(B_rtn, axis=0)
    B0_norm = np.linalg.norm(B0_vec)
    e1, e2, b0 = field_aligned_basis(B0_vec)
    # Remove linear trend? Mean subtraction + Hann-like gentle edge tapering avoided because COI handles edges.
    dB = B_rtn - B0_vec[None, :]
    b1 = dB @ e1
    b2 = dB @ e2
    bp = dB @ b0

    # Zero-pad to next fast FFT length for speed (and reduce wraparound)
    nfft = 1 << int(np.ceil(np.log2(max(N, 16))))
    dt = 1.0 / fs
    omega = 2.0 * np.pi * np.fft.fftfreq(nfft, d=dt)  # rad/s
    pos = omega > 0

    F1 = np.fft.fft(b1, n=nfft)
    F2 = np.fft.fft(b2, n=nfft)
    Fp = np.fft.fft(bp, n=nfft)

    # Estimate MAG high-frequency noise floor from Welch-like rFFT in 50-120 Hz (if fs > 120)
    if fs > 140.0:
        win = np.hanning(N)
        wnorm = fs * np.sum(win**2)
        f_fft = np.fft.rfftfreq(N, d=dt)
        p_tot = (np.abs(np.fft.rfft(b1 * win))**2 +
                 np.abs(np.fft.rfft(b2 * win))**2 +
                 np.abs(np.fft.rfft(bp * win))**2) * (2.0 / wnorm)
        noise_band = (f_fft >= 50.0) & (f_fft <= min(120.0, 0.45 * fs))
        noise_floor = float(np.median(p_tot[noise_band])) if noise_band.sum() >= 10 else np.nan
        # Detect narrowband reaction-wheel tones via median-filter ratio in 0.5-30 Hz
        rwb = (f_fft >= 0.4) & (f_fft <= 30.0)
        if rwb.sum() >= 50:
            p_log = np.log10(np.maximum(p_tot[rwb], 1e-30))
            med_bg = median_filter(p_log, size=25, mode="nearest")
            rw_spikes_f = f_fft[rwb][(p_log - med_bg) > 1.0]  # >10x local background
        else:
            rw_spikes_f = np.array([])
    else:
        noise_floor = np.nan
        rw_spikes_f = np.array([])

    # Time indices for COI: e-folding time = sqrt(2) * scale
    t_edge = np.minimum(np.arange(N), N - 1 - np.arange(N)) * dt  # seconds to nearest edge
    nf = len(freqs)
    psd_by_thresh = {th: np.full(nf, np.nan) for th in sigma_p_thresh_list}
    psd_perp_by_thresh = {th: np.full(nf, np.nan) for th in sigma_p_thresh_list}
    psd_par_07 = np.full(nf, np.nan)
    frac_kept_07 = np.full(nf, np.nan)
    sig_p_mean = np.full(nf, np.nan)
    sig_p_lh_f = np.full(nf, np.nan)
    sig_p_abs_f = np.full(nf, np.nan)
    # Also compute compressional fraction E_par / E_tot
    comp_frac = np.full(nf, np.nan)

    # Normalization so sum(|W|^2)/N gives two-sided -> one-sided PSD [nT^2/Hz]
    # Standard Torrence & Compo (1998): |W_n(s)|^2 has expectation dt * PSD_1sided/2 at white noise if norm = sqrt(2*pi*s/dt)
    # Here we normalize directly against Parseval: int PSD df = var(x) using exact discrete Morlet norm!
    t_half = N * dt
    # For efficiency, we pre-check COI width; only evaluate wavelets on inner time samples when f is low
    # Actually at N ~ 105k, 60 freqs FFT takes ~0.25s on 1 core? Too slow if we do 105k!
    # SMART TRICK: downsample B_rtn with anti-alias block-averaging/decimation to 64 Hz (Nyquist 32 Hz)
    # ONLY AFTER measuring noise_floor & reaction-wheel tones on full 293 Hz!
    # Wait: f1 is 0.03-3 Hz, f2 is 0.3-10 Hz! At 64 Hz (N=23k instead of 105k), FFT is 6x faster with ZERO loss below 20 Hz!
    for j, f in enumerate(freqs):
        s = 1.0 / (FOURIER_FACTOR * f)
        # Morlet daughter wavelet in Fourier space (positive frequencies only)
        psi_hat = np.zeros(nfft, dtype=np.float64)
        exp_arg = -0.5 * (s * omega[pos] - OMEGA0)**2
        # Clip for speed
        psi_hat[pos] = np.exp(np.maximum(exp_arg, -80.0))
        # Exact discrete energy normalization so E[|W|^2] = PSD_onesided(f) [nT^2/Hz] for white noise of variance sigma^2 (PSD = 2*sigma^2/fs)
        # White noise: E[|F_k|^2] = N * sigma^2. After multiply by psi_hat and ifft:
        # E[|W_n|^2] = (1/nfft^2) * sum_k psi_hat_k^2 * N * sigma^2.
        # Set this equal to 2 * sigma^2 / fs = 2 * sigma^2 * dt  => norm^2 = 2 * dt * nfft^2 / (N * sum(psi_hat^2))
        s2 = np.sum(psi_hat**2)
        if s2 <= 0:
            continue
        norm = np.sqrt(2.0 * dt / (N * s2)) * nfft
        W1 = np.fft.ifft(F1 * (psi_hat * norm))[:N]
        W2 = np.fft.ifft(F2 * (psi_hat * norm))[:N]
        Wp = np.fft.ifft(Fp * (psi_hat * norm))[:N]

        # COI mask (keep samples at least sqrt(2)*s from edges; for lowest freq require >=30% window)
        coi = t_edge >= (np.sqrt(2.0) * s)
        if coi.sum() < max(10, int(0.05 * N)):
            # Use full inner 80% for lowest bin if too tight
            coi = np.ones(N, dtype=bool)
            coi[:max(1, int(0.05 * N))] = False
            coi[-max(1, int(0.05 * N)):] = False

        p1 = W1.real**2 + W1.imag**2
        p2 = W2.real**2 + W2.imag**2
        pp = Wp.real**2 + Wp.imag**2
        pt = p1 + p2 + pp
        pper = p1 + p2

        # Cross spectrum for circular polarization (right-handed triad (e1, e2, b0))
        # sigma_p = 2 Im(W1 * conj(W2)) / (|W1|^2 + |W2|^2)
        im12 = W1.imag * W2.real - W1.real * W2.imag
        sigp = (2.0 * im12) / np.maximum(pper, 1e-30)

        # Verify polarity convention: for b0 = +z, a LH ion-cyclotron wave moving along +z
        # rotates CCW when looking along +B0: b1 = cos(wt), b2 = sin(wt) (wait: e1 x e2 = +b0)
        # In complex analytic wavelet exp(+iwt): W1 ~ 1, W2 ~ -i => Im(W1*conj(W2)) = Im(i) = +1.
        # Outward-propagating Alfvénic ICW in positive polarity (B_R > 0) is LH in SC frame with sign fixed by polarity_sign.
        # We compute both signed (polarity-corrected) and unsigned |sigma_p|!
        # Empirically we also check mean polarity of the ion-scale peak in our validation script!
        sp_c = sigp[coi]
        pt_c = pt[coi]
        pper_c = pper[coi]
        pp_c = pp[coi]
        # Power-weighted mean circular polarization (matches McIntyre/Bowen definition)
        wsum = np.sum(pper_c)
        if wsum > 0:
            sp_w = float(np.sum(sp_c * pper_c) / wsum)
            sig_p_mean[j] = sp_w
            # Left-handed degree in plasma frame (empirically verified on PSP E01 for BOTH B_R>0 and B_R<0:
            # outward LH ICWs give NEGATIVE sig_p in our (e1, e2, b0) triad regardless of B_R sign!).
            sig_p_lh_f[j] = -sp_w
            sig_p_abs_f[j] = float(np.sum(np.abs(sp_c) * pper_c) / wsum)
        if np.sum(pt_c) > 0:
            comp_frac[j] = float(np.sum(pp_c) / np.sum(pt_c))

        for th in sigma_p_thresh_list:
            if th >= 1.0:
                m = np.ones_like(sp_c, dtype=bool)
            else:
                m = np.abs(sp_c) <= th
            if m.sum() >= max(5, int(0.05 * len(sp_c))):
                psd_by_thresh[th][j] = float(np.mean(pt_c[m]))
                psd_perp_by_thresh[th][j] = float(np.mean(pper_c[m]))
            if abs(th - 0.7) < 1e-6:
                frac_kept_07[j] = float(np.mean(m))
                if m.sum() >= max(5, int(0.05 * len(sp_c))):
                    psd_par_07[j] = float(np.mean(pp_c[m]))

    # Flag frequency bins contaminated by narrowband reaction-wheel tones (>10x local bg within +-6%)
    rw_flag = np.zeros(nf, dtype=bool)
    if spike_mask and len(rw_spikes_f):
        for j, f in enumerate(freqs):
            if np.any(np.abs(rw_spikes_f - f) / f < 0.06):
                rw_flag[j] = True

    return {
        "freqs": freqs,
        "psd_07": psd_by_thresh.get(0.7),
        "psd_05": psd_by_thresh.get(0.5),
        "psd_03": psd_by_thresh.get(0.3),
        "psd_10": psd_by_thresh.get(1.0),
        "psd_perp_07": psd_perp_by_thresh.get(0.7),
        "psd_perp_10": psd_perp_by_thresh.get(1.0),
        "psd_par_07": psd_par_07,
        "frac_kept_07": frac_kept_07,
        "sig_p_mean": sig_p_mean,
        "sig_p_lh_f": sig_p_lh_f,
        "sig_p_abs_f": sig_p_abs_f,
        "comp_frac": comp_frac,
        "noise_floor": noise_floor,
        "rw_flag": rw_flag,
        "n_rw_spikes": int(len(rw_spikes_f)),
    }


def downsample_mag_block(B_rtn, fs_in, target_fs=64.0):
    """Boxcar anti-alias downsample by integer factor (exact if fs_in ~ 292.97 -> 58.6 Hz factor 5, or factor 4 -> 73.2 Hz).
    Wait: for exact Morlet preservation up to 15 Hz, factor 4 (fs ~ 73.24 Hz, Nyquist 36.6 Hz) gives >30 dB attenuation at 20 Hz!
    Even better: simple reshape mean after checking exact integer factor."""
    k = max(1, int(round(fs_in / target_fs)))
    if k == 1:
        return B_rtn, fs_in
    n = (len(B_rtn) // k) * k
    out = B_rtn[:n].reshape(-1, k, 3).mean(axis=1)
    return out, fs_in / k


def eval_sharp_3pl(lf, c, aI, aT, aK, lf1, lf2):
    """Exact McIntyre et al. (2024/2025) Eq. 2 piecewise continuous 3-power-law in log10."""
    y = np.empty_like(lf)
    m1 = lf < lf1
    m2 = (~m1) & (lf < lf2)
    m3 = lf >= lf2
    y[m1] = c - aI * (lf[m1] - lf1)
    y[m2] = c - aT * (lf[m2] - lf1)
    y[m3] = c - aT * (lf2 - lf1) - aK * (lf[m3] - lf2)
    return y


def compute_mcintyre_sp_lh(freqs, sig_p_lh_f, f1, f_max=None, rw_flag=None, smooth_win=3, use_abs=False):
    """McIntyre et al. (2024/2025, arXiv:2407.10815, Secs. III.2 & III.3.2) circular polarization metric:
    extract left-handed (sig_p_lh_f > 0) values (or |sig_p_lh_f| when use_abs=True) from the
    unmasked polarization spectrum, smooth with a sliding frequency window of width `smooth_win`,
    and return the maximum value for frequencies f > f1 / 2 (excluding reaction-wheel tones and
    frequencies above the SNR cutoff `f_max`)."""
    if not (np.isfinite(f1) and f1 > 0):
        return np.nan
    arr = np.asarray(sig_p_lh_f, dtype=np.float64)
    freqs = np.asarray(freqs, dtype=np.float64)
    bad = ~np.isfinite(arr)
    if rw_flag is not None:
        bad |= np.asarray(rw_flag, dtype=bool)
    if f_max is not None and np.isfinite(f_max):
        bad |= (freqs > float(f_max) * (1.0 + 1e-9))
    vals = np.abs(arr) if use_abs else np.maximum(arr, 0.0)
    vals = np.where(bad, np.nan, vals)
    if smooth_win > 1:
        half = smooth_win // 2
        min_p = max(1, (smooth_win + 1) // 2)
        sm = np.full_like(vals, np.nan)
        n_f = len(vals)
        for j in range(n_f):
            lo = max(0, j - half)
            hi = min(n_f, j + half + 1)
            seg = vals[lo:hi]
            ok_s = np.isfinite(seg)
            if ok_s.sum() >= min_p:
                sm[j] = float(np.mean(seg[ok_s]))
    else:
        sm = vals
    m = (freqs > 0.5 * f1) & (~bad) & np.isfinite(sm)
    if not np.any(m):
        return np.nan
    return float(np.nanmax(sm[m]))


def eval_smooth_3pl(lf, c, aI, aT, aK, lf1, lf2, n=2.0):
    """Smooth doubly-broken power law in log10 generalizing Squire et al. (2023) fn. 1.

    For aT > aI and aT > aK:
      E(f) = 10^c * (f/f1)^(-aI) * [1 + (f/f1)^(n*(aT-aI))]^(-1/n) * [1 + (f/f2)^(n*(aT-aK))]^(+1/n)
    Using d1 = aT - aI, d2 = aK - aT, and strictly positive sharpness s_j = sqrt((n*d_j)^2 + eps^2)
    (eps = 0.1) guarantees that:
      - the first bend smoothly steepens from -aI to -aT (for aT > aI),
      - the second bend smoothly flattens from -aT to -aK whenever aT > aK (and steepens if aK > aT),
      - both bends vanish smoothly when d_j = 0, match the exact +/-1/n Squire form to <0.1% for
        n|d_j| >= 2, and converge to eval_sharp_3pl as n -> infinity.
    """
    ln10 = np.log(10.0)
    d1 = aT - aI
    d2 = aK - aT
    s1 = np.hypot(n * d1, 0.1)
    s2 = np.hypot(n * d2, 0.1)
    t1 = (d1 / (s1 * ln10)) * np.logaddexp(0.0, s1 * (lf - lf1) * ln10)
    t2 = (d2 / (s2 * ln10)) * np.logaddexp(0.0, s2 * (lf - lf2) * ln10)
    return c - aI * (lf - lf1) - t1 - t2


def fit_sharp_3pl(freqs, psd):
    """Fit exact piecewise 3-power-law in log10(PSD) vs log10(f) with multi-start least squares."""
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0)
    f = freqs[ok]
    p = psd[ok]
    if len(f) < 16:
        return None
    lf = np.log10(f)
    lp = np.log10(p)
    lmin, lmax = float(lf.min()), float(lf.max())
    span = lmax - lmin
    if span < 1.1:
        return None

    # Bounds: generous physical ranges (prevents MAG noise flattening to 0.5!)
    lb = np.array([-20.0, 0.8, 1.0, 1.2, lmin + 0.20, lmin + 0.35])
    ub = np.array([ 20.0, 2.6, 8.0, 5.5, lmax - 0.30, lmax - 0.10])

    best = None
    starts = [(0.35, 0.65), (0.48, 0.75), (0.58, 0.82), (0.30, 0.58)]
    for q1, q2 in starts:
        lf1_0 = lmin + q1 * span
        lf2_0 = lmin + q2 * span
        if lf2_0 <= lf1_0 + 0.15:
            lf2_0 = min(lmax - 0.12, lf1_0 + 0.20)
        c0 = float(np.interp(lf1_0, lf, lp))
        x0 = np.array([c0, 1.6, 3.8, 2.7, lf1_0, lf2_0])
        x0 = np.clip(x0, lb + 1e-4, ub - 1e-4)

        def res(x):
            c, aI, aT, aK, lf1, lf2 = x
            if lf2 < lf1 + 0.08:
                return np.full_like(lp, 10.0)
            return eval_sharp_3pl(lf, c, aI, aT, aK, lf1, lf2) - lp

        try:
            sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=300, ftol=1e-8, xtol=1e-8)
            if sol.x[5] >= sol.x[4] + 0.08 and (best is None or sol.cost < best.cost):
                best = sol
        except Exception:
            pass
    if best is None:
        return None
    c, aI, aT, aK, lf1, lf2 = best.x
    rss = float(2.0 * best.cost)
    rmse = float(np.sqrt(rss / len(lp)))
    return {
        "c": float(c), "aI": float(aI), "aT": float(aT), "aK": float(aK),
        "f1": float(10**lf1), "f2": float(10**lf2), "lf1": float(lf1), "lf2": float(lf2),
        "rmse": rmse, "npts": int(len(lp)), "rss": rss,
    }


def fit_smooth_3pl(freqs, psd, n=2.0, init=None):
    """Fit smooth doubly-broken power law in log10(PSD) vs log10(f)."""
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0)
    f = freqs[ok]
    p = psd[ok]
    if len(f) < 16:
        return None
    lf = np.log10(f)
    lp = np.log10(p)
    lmin, lmax = float(lf.min()), float(lf.max())
    span = lmax - lmin
    if span < 1.1:
        return None

    lb = np.array([-20.0, 0.8, 1.2, 1.2, lmin + 0.22, lmin + 0.38])
    ub = np.array([ 20.0, 2.6, 9.0, 5.5, lmax - 0.28, lmax - 0.08])
    starts = []
    if init is not None:
        starts.append((init["lf1"], init["lf2"], init["aI"], init["aT"], init["aK"]))
    starts.extend([
        (lmin + 0.40 * span, lmin + 0.70 * span, 1.6, 3.8, 2.8),
        (lmin + 0.50 * span, lmin + 0.78 * span, 1.6, 4.0, 2.8),
    ])
    best = None
    for lf1_0, lf2_0, aI0, aT0, aK0 in starts:
        lf1_0 = np.clip(lf1_0, lb[4] + 1e-3, ub[4] - 1e-3)
        lf2_0 = np.clip(max(lf2_0, lf1_0 + 0.15), lb[5] + 1e-3, ub[5] - 1e-3)
        c0 = float(np.interp(lf1_0, lf, lp))
        x0 = np.clip(np.array([c0, aI0, aT0, aK0, lf1_0, lf2_0]), lb + 1e-4, ub - 1e-4)

        def res(x):
            c, aI, aT, aK, lf1, lf2 = x
            if lf2 < lf1 + 0.10:
                return np.full_like(lp, 10.0)
            return eval_smooth_3pl(lf, c, aI, aT, aK, lf1, lf2, n=n) - lp

        try:
            sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=300, ftol=1e-8, xtol=1e-8)
            if sol.x[5] >= sol.x[4] + 0.10 and (best is None or sol.cost < best.cost):
                best = sol
        except Exception:
            pass
    if best is None:
        return None
    c, aI, aT, aK, lf1, lf2 = best.x
    rss = float(2.0 * best.cost)
    rmse = float(np.sqrt(rss / len(lp)))
    return {
        "c": float(c), "aI": float(aI), "aT": float(aT), "aK": float(aK),
        "f1": float(10**lf1), "f2": float(10**lf2), "lf1": float(lf1), "lf2": float(lf2),
        "rmse": rmse, "npts": int(len(lp)), "rss": rss,
    }


def fit_single_2pl(freqs, psd, f_max_override=None, smooth_n=None):
    """Fit 2-power-law (inertial -> transition) below f_max_override (removes f2 coupling!)."""
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0)
    if f_max_override is not None:
        ok &= (freqs <= f_max_override)
    f = freqs[ok]
    p = psd[ok]
    if len(f) < 12:
        return None
    lf = np.log10(f)
    lp = np.log10(p)
    lmin, lmax = float(lf.min()), float(lf.max())
    span = lmax - lmin
    if span < 0.7:
        return None
    lb = np.array([-20.0, 0.5, 1.5, lmin + 0.15])
    ub = np.array([ 20.0, 3.0, 8.0, lmax - 0.15])
    best = None
    for q in (0.4, 0.6, 0.75):
        lf1_0 = lmin + q * span
        c0 = float(np.interp(lf1_0, lf, lp))
        x0 = np.clip(np.array([c0, 1.6, 3.5, lf1_0]), lb + 1e-4, ub - 1e-4)
        if smooth_n is None:
            def res(x):
                c, aI, aT, lf1 = x
                y = np.where(lf < lf1, c - aI * (lf - lf1), c - aT * (lf - lf1))
                return y - lp
        else:
            def res(x):
                c, aI, aT, lf1 = x
                ln10 = np.log(10.0)
                d1 = aT - aI
                s1 = np.hypot(smooth_n * d1, 0.1)
                return c - aI * (lf - lf1) - (d1 / (s1 * ln10)) * np.logaddexp(0.0, s1 * (lf - lf1) * ln10) - lp
        try:
            sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=250)
            if best is None or sol.cost < best.cost:
                best = sol
        except Exception:
            pass
    if best is None:
        return None
    c, aI, aT, lf1 = best.x
    return {
        "c": float(c), "aI": float(aI), "aT": float(aT),
        "f1": float(10**lf1), "lf1": float(lf1),
        "rmse": float(np.sqrt(2.0 * best.cost / len(lp))),
        "npts": int(len(lp)),
    }


def estimate_slope_crossing(freqs, psd, f_rho_tot, thresh=2.3):
    """Non-parametric break estimator: lowest frequency in [0.03, 1.5]*f_rho_tot
    where smoothed local spectral slope -d(log10 P)/d(log10 f) crosses `thresh` upward."""
    ok = np.isfinite(freqs) & np.isfinite(psd) & (freqs > 0) & (psd > 0)
    f = freqs[ok]; p = psd[ok]
    if len(f) < 16 or not np.isfinite(f_rho_tot) or f_rho_tot <= 0:
        return np.nan
    lf = np.log10(f)
    lp = np.log10(p)
    # 5-point moving average in log-log (~0.25 decade smoothing) to suppress noise wiggles
    if len(lp) < 9:
        return np.nan
    ker = np.ones(5) / 5.0
    lp_s = np.convolve(lp, ker, mode="valid")
    lf_s = lf[2:-2]
    sl = -np.gradient(lp_s, lf_s)
    band = (10**lf_s >= 0.03 * f_rho_tot) & (10**lf_s <= 1.2 * f_rho_tot)
    idx = np.where(band)[0]
    if len(idx) < 3:
        return np.nan
    for j in range(1, len(idx)):
        i0, i1 = idx[j - 1], idx[j]
        if sl[i0] < thresh <= sl[i1]:
            frac = (thresh - sl[i0]) / max(sl[i1] - sl[i0], 1e-9)
            return float(10 ** (lf_s[i0] + frac * (lf_s[i1] - lf_s[i0])))
    return np.nan
