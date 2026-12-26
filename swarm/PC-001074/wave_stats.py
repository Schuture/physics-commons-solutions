"""Individual wave extraction (zero-crossing heights & crests), moments, and cluster bootstrap CIs."""
from __future__ import annotations
import math
import numpy as np
from numba import njit


@njit(cache=True)
def _zero_crossing_1d_njit(y: np.ndarray, mode: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Extract individual wave heights H and crest heights eta_c from a 1D record y.

    mode == 0: zero-downcrossing (recommended standard; matches DNV/Forristall/Knobler).
    mode == 1: zero-upcrossing.
    Uses linear interpolation for crossing positions and 3-point parabolic refinement
    for crest/trough extrema so discrete sampling does not clip peaks!
    """
    n = len(y)
    # Collect crossing indices (integer index i such that crossing is between i and i+1)
    cross = np.empty(n, dtype=np.int64)
    nc = 0
    for i in range(n - 1):
        if mode == 0:
            if y[i] >= 0.0 and y[i + 1] < 0.0:
                cross[nc] = i
                nc += 1
        else:
            if y[i] <= 0.0 and y[i + 1] > 0.0:
                cross[nc] = i
                nc += 1
    if nc < 2:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)

    H = np.empty(nc - 1, dtype=np.float64)
    C = np.empty(nc - 1, dtype=np.float64)
    nw = 0
    for k in range(nc - 1):
        i0 = cross[k] + 1
        i1 = cross[k + 1]
        if i1 < i0:
            continue
        imax = i0
        imin = i0
        vmax = y[i0]
        vmin = y[i0]
        for i in range(i0 + 1, i1 + 1):
            yi = y[i]
            if yi > vmax:
                vmax = yi
                imax = i
            if yi < vmin:
                vmin = yi
                imin = i
        # Parabolic refinement at interior extrema
        if 0 < imax < n - 1:
            yl, yc, yr = y[imax - 1], y[imax], y[imax + 1]
            den = yl - 2.0 * yc + yr
            if den < -1e-15:
                dx = 0.5 * (yl - yr) / den
                if -0.5 <= dx <= 0.5:
                    vmax = yc - 0.25 * (yl - yr) * dx
        if 0 < imin < n - 1:
            yl, yc, yr = y[imin - 1], y[imin], y[imin + 1]
            den = yl - 2.0 * yc + yr
            if den > 1e-15:
                dx = 0.5 * (yl - yr) / den
                if -0.5 <= dx <= 0.5:
                    vmin = yc - 0.25 * (yl - yr) * dx
        # Guard against tiny spurious zero-crossings in high-freq ripples (< 1e-4? No, keep all real waves!)
        H[nw] = vmax - vmin
        C[nw] = vmax
        nw += 1
    return H[:nw], C[:nw]


def extract_spatial_waves(eta_2d: np.ndarray, row_step: int = 1, mode: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Extract zero-crossing H and eta_c along x-transects of eta_2d[Ny, Nx] (periodic wrap ignored)."""
    Hs, Cs = [], []
    for iy in range(0, eta_2d.shape[0], row_step):
        h, c = _zero_crossing_1d_njit(np.ascontiguousarray(eta_2d[iy], dtype=np.float64), mode)
        if len(h) > 0:
            Hs.append(h)
            Cs.append(c)
    if not Hs:
        return np.empty(0), np.empty(0)
    return np.concatenate(Hs), np.concatenate(Cs)


def extract_buoy_waves(eta_t: np.ndarray, mode: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Extract zero-crossing H and eta_c from virtual buoy time series eta_t[n_buoys, n_times]."""
    Hs, Cs = [], []
    for ib in range(eta_t.shape[0]):
        h, c = _zero_crossing_1d_njit(np.ascontiguousarray(eta_t[ib], dtype=np.float64), mode)
        if len(h) > 0:
            Hs.append(h)
            Cs.append(c)
    if not Hs:
        return np.empty(0), np.empty(0)
    return np.concatenate(Hs), np.concatenate(Cs)


def field_moments(eta: np.ndarray) -> tuple[float, float, float]:
    """Return (sigma, skewness lam3, excess kurtosis lam40 = kappa - 3)."""
    e = eta - np.mean(eta)
    m2 = float(np.mean(e * e))
    sig = math.sqrt(m2)
    if sig <= 0.0:
        return 0.0, 0.0, 0.0
    m3 = float(np.mean(e * e * e))
    m4 = float(np.mean(e * e * e * e))
    return sig, m3 / (sig ** 3), m4 / (m2 * m2) - 3.0


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score 95% confidence interval for binomial proportion k / n."""
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    rad = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return max(0.0, ctr - rad), min(1.0, ctr + rad)


def cluster_bootstrap_rate(
    counts: np.ndarray, totals: np.ndarray, n_boot: int = 2000, seed: int = 42
) -> tuple[float, float, float]:
    """Realization-level cluster bootstrap mean and 95% CI for exceedance probability sum(counts)/sum(totals)."""
    counts = np.asarray(counts, dtype=np.float64)
    totals = np.asarray(totals, dtype=np.float64)
    p_hat = float(np.sum(counts) / np.sum(totals))
    n_r = len(counts)
    if n_r < 2:
        return p_hat, p_hat, p_hat
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_r, size=(n_boot, n_r))
    p_b = np.sum(counts[idx], axis=1) / np.sum(totals[idx], axis=1)
    lo, hi = np.percentile(p_b, [2.5, 97.5])
    return p_hat, float(lo), float(hi)


def cluster_bootstrap_diff(
    c_a: np.ndarray, t_a: np.ndarray, c_b: np.ndarray, t_b: np.ndarray, n_boot: int = 2000, seed: int = 42
) -> tuple[float, float, float]:
    """Paired realization-level cluster bootstrap for difference P_a - P_b (exploiting common random phases!)."""
    c_a = np.asarray(c_a, dtype=np.float64)
    t_a = np.asarray(t_a, dtype=np.float64)
    c_b = np.asarray(c_b, dtype=np.float64)
    t_b = np.asarray(t_b, dtype=np.float64)
    d_hat = float(np.sum(c_a) / np.sum(t_a) - np.sum(c_b) / np.sum(t_b))
    n_r = len(c_a)
    if n_r < 2:
        return d_hat, d_hat, d_hat
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_r, size=(n_boot, n_r))
    pa = np.sum(c_a[idx], axis=1) / np.sum(t_a[idx], axis=1)
    pb = np.sum(c_b[idx], axis=1) / np.sum(t_b[idx], axis=1)
    lo, hi = np.percentile(pa - pb, [2.5, 97.5])
    return d_hat, float(lo), float(hi)


def cluster_bootstrap_mean(x: np.ndarray, n_boot: int = 2000, seed: int = 42) -> tuple[float, float, float]:
    """Bootstrap mean and 95% CI across independent realizations."""
    x = np.asarray(x, dtype=np.float64)
    m = float(np.mean(x))
    n = len(x)
    if n < 2:
        return m, m, m
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    mb = np.mean(x[idx], axis=1)
    lo, hi = np.percentile(mb, [2.5, 97.5])
    return m, float(lo), float(hi)


def free_wave_dispersion_filter_3d(
    eta_tyx: np.ndarray, dt: float, K_grid: np.ndarray, domega_rel: float = 0.25, domega_abs: float = 0.15, g: float = 1.0
) -> np.ndarray:
    """Filter spatio-temporal surface elevation eta(t, y, x) around linear dispersion shell omega = sqrt(g|k|).

    Follows Maestrini et al. (2026) bound-mode filter principle using a smooth Gaussian/super-Gaussian
    bandpass around |omega| = sqrt(g|k|) to separate free waves from 2nd/3rd-order bound harmonics
    (which sit near |omega| ~ 2*omega_p or 0, off the linear dispersion surface).
    Note: eta_tyx is windowed in time with a cosine-taper Tukey window (alpha=0.1) to limit leakage.
    """
    nt, ny, nx = eta_tyx.shape
    # Tukey window along time (keep interior 80% flat!)
    win = np.ones(nt)
    m = max(1, int(0.1 * nt))
    taper = 0.5 * (1.0 - np.cos(np.pi * np.arange(m) / m))
    win[:m] = taper
    win[-m:] = taper[::-1]
    e_win = eta_tyx * win[:, None, None]

    F = np.fft.fftn(e_win)
    om_t = np.abs(np.fft.fftfreq(nt, d=dt) * 2.0 * np.pi)  # (nt,)
    om_lin = np.sqrt(g * K_grid)  # (ny, nx)
    # Half-width: max(domega_abs, domega_rel * om_lin)
    hw = np.maximum(domega_abs, domega_rel * om_lin)
    dist = np.abs(om_t[:, None, None] - om_lin[None, :, :])
    # Smooth order-4 super-Gaussian passband around dispersion shell
    mask = np.exp(-((dist / hw[None, :, :]) ** 4))
    mask[:, 0, 0] = 0.0
    out = np.fft.ifftn(F * mask).real
    # Note: divide by window on interior where win == 1 -> unchanged!
    return out
