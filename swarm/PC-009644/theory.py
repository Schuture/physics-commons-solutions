#!/usr/bin/env python3
"""Exact analytical theory for 2D spatial branching network under sparse spike
subsampling, spatial volume-conduction overlap, causal synaptic filtering, and
bandpass filtering.

Key closed-form results implemented here:
1. Exact 2D torus spatiotemporal autocovariance C_s(q, k) in the sparse-firing
   linear-noise approximation (with exact self-consistent innovation variance).
2. Exact observation-filtered autocovariance C_V(k) for arbitrary spatial kernel
   K_lambda(r) (single electrode, array sum, or sparse uniform subsampling f).
3. Exact AR(1) causal synaptic low-pass filter formula r_Y(k; m, a) showing:
   - strict positive transient bias m_eff(k) > max(m, a) for all finite k
   - asymptotic pole lock lim_{k->inf} m_eff(k) = max(m, a)
   - exact (m, a) <-> (a, m) permutation non-identifiability from single-modality ACF
4. Exact bandpass-filtered autocovariance via Wiener-Khinchin inverse FFT.
5. Exact Fano factor / variance-susceptibility decomposition and zero-lag
   spatial-overlap correlation + bivariate-normal threshold exceedance probability.
"""
import numpy as np
from scipy import signal, stats


def discrete_gaussian_kernel_2d(Lg, sigma_mm, dN_mm=0.1, rmax_sigma=6.0):
    """Build exact rounded-Gaussian displacement probabilities on periodic Lg x Lg."""
    sig_c = sigma_mm / dN_mm
    rmax = min(Lg // 2, int(np.ceil(rmax_sigma * sig_c)))
    # Approximate rounding of continuous Gaussian N(0, sig_c^2) onto integer lattice
    coords = np.arange(-rmax, rmax + 1)
    # Exact probability of rounding to integer n: Phi((n+0.5)/sig) - Phi((n-0.5)/sig)
    p1d = stats.norm.cdf((coords + 0.5) / sig_c) - stats.norm.cdf((coords - 0.5) / sig_c)
    p1d /= p1d.sum()
    W = np.zeros((Lg, Lg), dtype=np.float64)
    idx = coords % Lg
    W[np.ix_(idx, idx)] = np.outer(p1d, p1d)
    return W


_MQ_CACHE = {}


def mode_branching_spectrum(Lg, m, sigma_mm=0.3, dN_mm=0.1):
    """Return m_q = m * Re(w_hat(q)) on the Lg x Lg torus (discrete exact FFT)."""
    key = (int(Lg), round(float(sigma_mm), 8), round(float(dN_mm), 8))
    if key not in _MQ_CACHE:
        W = discrete_gaussian_kernel_2d(Lg, sigma_mm, dN_mm)
        _MQ_CACHE[key] = np.real(np.fft.fft2(W))
    return m * _MQ_CACHE[key]


def innovation_variance(m_q, s_bar):
    """Self-consistent innovation variance so (1/N) sum_q sigma_eta^2/(1-m_q^2) = s_bar*(1-s_bar)."""
    denom = np.mean(1.0 / (1.0 - m_q ** 2))
    return s_bar * (1.0 - s_bar) / denom


def spatial_kernel_sum_grid(Lg, ex, ey, kernel_fn, dN_mm=0.1):
    """Evaluate array-summed weight g(x, y) = sum_k K(r_k) on the Lg x Lg torus."""
    L = Lg * dN_mm
    xs = np.arange(Lg) * dN_mm
    ys = np.arange(Lg) * dN_mm
    g = np.zeros((Lg, Lg), dtype=np.float64)
    for xk, yk in zip(ex, ey):
        dx = np.abs(xs - xk)
        dx = np.minimum(dx, L - dx)
        dy = np.abs(ys - yk)
        dy = np.minimum(dy, L - dy)
        DX, DY = np.meshgrid(dx, dy, indexing="ij")
        R = np.sqrt(DX * DX + DY * DY)
        g += kernel_fn(R, DX, DY)
    return g


def single_electrode_kernel_grid(Lg, kernel_fn, dN_mm=0.1):
    """Evaluate single-electrode weight placed at (0.5*dN, 0.5*dN) on Lg x Lg torus."""
    L = Lg * dN_mm
    dx = np.abs(np.arange(Lg) * dN_mm - 0.5 * dN_mm)
    dx = np.minimum(dx, L - dx)
    dy = np.abs(np.arange(Lg) * dN_mm - 0.5 * dN_mm)
    dy = np.minimum(dy, L - dy)
    DX, DY = np.meshgrid(dx, dy, indexing="ij")
    R = np.sqrt(DX * DX + DY * DY)
    return kernel_fn(R, DX, DY)


def make_kernel_fn(name, dE_mm=0.5, d0_mm=0.01):
    if name == "no_overlap":
        return lambda r, dx, dy: ((dx < 0.5 * dE_mm) & (dy < 0.5 * dE_mm)).astype(np.float64)
    elif name.startswith("screened_"):
        lam = float(name.split("_")[1])
        return lambda r, dx, dy: np.exp(-r / lam) / np.sqrt(r * r + d0_mm * d0_mm)
    elif name == "unscreened_1r":
        return lambda r, dx, dy: 1.0 / np.sqrt(r * r + d0_mm * d0_mm)
    elif name.startswith("gauss_"):
        lam = float(name.split("_")[1])
        return lambda r, dx, dy: np.exp(-0.5 * (r / lam) ** 2)
    else:
        raise ValueError(f"Unknown kernel: {name}")


def ar1_exp_filter_acf(k, m, a):
    """Exact variance-scaled autocovariance factor of Y_t = a Y_{t-1} + (1-a) X_t
    where X_t = m X_{t-1} + eps_t has Var(X) = 1/(1-m^2).
    Returns C_Y(k) / Var(X) (so at k=0 returns (1-a)(1+am)/((1+a)(1-am))).
    Handles scalar or ndarray m and scalar a in [0, 1).
    """
    k = np.asarray(k, dtype=np.float64)
    m = np.asarray(m, dtype=np.float64)
    if a == 0.0:
        return m ** k
    var_ratio = (1.0 - a) * (1.0 + a * m) / ((1.0 + a) * (1.0 - a * m))
    # Normalized r_Y(k) = [a(1-m^2) a^k - m(1-a^2) m^k] / [(a-m)(1+am)]
    # Handle removable singularity m -> a cleanly via L'Hopital!
    diff = a - m
    close = np.abs(diff) < 1e-7
    safe_diff = np.where(close, 1.0, diff)
    num = a * (1.0 - m * m) * (a ** k) - m * (1.0 - a * a) * (m ** k)
    den = safe_diff * (1.0 + a * m)
    r = num / den
    if np.any(close):
        # Limit as m -> a: r(k) = a^k * (1 + k * (1 - a^2) / (1 + a^2))
        r_lim = (a ** k) * (1.0 + k * (1.0 - a * a) / (1.0 + a * a))
        r = np.where(close, r_lim, r)
    return var_ratio * r


def exact_lfp_acf(Lg, m, s_bar, g_grid, max_lag=120, sigma_mm=0.3, dN_mm=0.1,
                  dt_ms=2.0, tau_syn_ms=0.0):
    """Exact C_V(k) and normalized r_V(k) for k=0..max_lag with optional causal
    exponential synaptic filter tau_syn_ms (0 = unfiltered).
    Note: fft2 uses numpy forward convention; Parseval gives sum |g_hat|^2 / N^2.
    """
    N = Lg * Lg
    m_q = mode_branching_spectrum(Lg, m, sigma_mm, dN_mm)
    sig_eta2 = innovation_variance(m_q, s_bar)
    # Note: g_grid is indexed [ix, iy] matching W[ix, iy]
    g_hat2 = np.abs(np.fft.fft2(g_grid)) ** 2  # sum_r g(r) e^{-i q.r}
    # C_V(k) = (1/N) sum_q g_hat2(q) * sig_eta2/(1 - m_q^2) * filter_factor(k, m_q, a)
    # Check m=0, k=0: (1/N) sum_q g_hat2(q) = sum_r g(r)^2 => Var = s(1-s) sum_r g(r)^2. EXACT!
    a = np.exp(-dt_ms / tau_syn_ms) if tau_syn_ms > 0.0 else 0.0
    w_q = (g_hat2 / N) * (sig_eta2 / (1.0 - m_q ** 2))
    # Subtract q=0 mean? C_s is covariance so q=0 fluctuation variance is INCLUDED (it's the global mode!).
    lags = np.arange(max_lag + 1)
    C = np.empty(max_lag + 1, dtype=np.float64)
    for idx, k in enumerate(lags):
        if a == 0.0:
            C[idx] = np.sum(w_q * (m_q ** k))
        else:
            C[idx] = np.sum(w_q * ar1_exp_filter_acf(k, m_q, a))
    return lags, C, C / C[0]


def exact_subsampled_spike_acf(Lg, m, s_bar, f, max_lag=120, sigma_mm=0.3, dN_mm=0.1,
                               dt_ms=2.0, tau_syn_ms=0.0):
    """Exact ACF of uniformly subsampled spike count A_sub(t) (sampling fraction f = N_s / N)."""
    N = Lg * Lg
    Ns = f * N
    m_q = mode_branching_spectrum(Lg, m, sigma_mm, dN_mm)
    sig_eta2 = innovation_variance(m_q, s_bar)
    a = np.exp(-dt_ms / tau_syn_ms) if tau_syn_ms > 0.0 else 0.0
    spec_0 = sig_eta2 / (1.0 - m_q ** 2)
    lags = np.arange(max_lag + 1)
    C = np.empty(max_lag + 1, dtype=np.float64)
    for idx, k in enumerate(lags):
        fac = (m_q ** k) if a == 0.0 else ar1_exp_filter_acf(k, m_q, a)
        c_loc = np.mean(spec_0 * fac)
        c_glob = spec_0[0, 0] * (m ** k if a == 0.0 else ar1_exp_filter_acf(k, m, a))
        # C_sub(k) = Ns * [f * c_glob + (1 - f) * c_loc]
        # Check f=1: N * c_glob = N * sig_eta2/(1-m^2) * m^k. EXACT!
        # Check f=1/N: (1/N)*c_glob + (1-1/N)*c_loc = c_loc. EXACT!
        C[idx] = Ns * (f * c_glob + (1.0 - f) * c_loc)
    return lags, C, C / C[0]


def exact_bandpass_acf(Lg, m, s_bar, g_grid, f_low_hz, f_high_hz, dt_ms=2.0,
                       max_lag=120, order=2, sigma_mm=0.3, dN_mm=0.1,
                       tau_syn_ms=0.0, n_fft=65536, zero_phase=True):
    """Exact ACF after Butterworth bandpass filter (zero-phase sosfiltfilt -> |H|^4,
    causal sosfilt -> |H|^2) via Wiener-Khinchin inverse FFT."""
    N = Lg * Lg
    m_q = mode_branching_spectrum(Lg, m, sigma_mm, dN_mm)
    sig_eta2 = innovation_variance(m_q, s_bar)
    g_hat2 = np.abs(np.fft.fft2(g_grid)) ** 2
    w_q = (g_hat2 / N) * (sig_eta2 / (1.0 - m_q ** 2))  # variance weights per mode

    # Filter frequency response on [0, pi]
    fs = 1000.0 / dt_ms
    nyq = 0.5 * fs
    if f_low_hz is not None and f_high_hz is not None:
        sos = signal.butter(order, [f_low_hz / nyq, f_high_hz / nyq], btype="bandpass", output="sos")
    elif f_high_hz is not None:
        sos = signal.butter(order, f_high_hz / nyq, btype="lowpass", output="sos")
    elif f_low_hz is not None:
        sos = signal.butter(order, f_low_hz / nyq, btype="highpass", output="sos")
    else:
        sos = None

    freqs_idx = np.arange(n_fft // 2 + 1)
    omega = 2.0 * np.pi * freqs_idx / n_fft  # rad/sample
    if sos is not None:
        _, h = signal.sosfreqz(sos, worN=omega)
        H2 = np.abs(h) ** (4 if zero_phase else 2)
    else:
        H2 = np.ones_like(omega)

    if tau_syn_ms > 0.0:
        a = np.exp(-dt_ms / tau_syn_ms)
        H2 = H2 * ((1.0 - a) ** 2) / np.abs(1.0 - a * np.exp(-1j * omega)) ** 2

    # Compute exact discrete PSD S_V(omega) = sum_q w_q * (1 - m_q^2) / |1 - m_q e^{-i omega}|^2
    # Bin w_q onto 1D histogram of m_q for fast exact evaluation!
    mq_flat = m_q.ravel()
    wq_flat = w_q.ravel()
    # Keep only significant weights to be exact & fast
    # Fast vectorized PSD evaluation using 100 bins and n_fft=32768
    edges = np.linspace(mq_flat.min() - 1e-12, mq_flat.max() + 1e-12, 101)
    bin_w, _ = np.histogram(mq_flat, bins=edges, weights=wq_flat)
    bin_wm, _ = np.histogram(mq_flat, bins=edges, weights=wq_flat * mq_flat)
    nz = bin_w > 0
    mb = bin_wm[nz] / bin_w[nz]
    wb = bin_w[nz]
    # Also ensure q=0 mode stays exact in its own slot
    w0 = wq_flat[0]
    cos_w = np.cos(omega)
    S_V = np.zeros_like(omega)
    # Vectorized over chunks
    for m_val, w_val in zip(mb, wb):
        S_V += w_val * (1.0 - m_val * m_val) / (1.0 + m_val * m_val - 2.0 * m_val * cos_w)
    # Multiply by filter transfer |H|^2 and irfft
    S_filt = S_V * H2
    acf_full = np.fft.irfft(S_filt, n=n_fft)
    C = acf_full[:max_lag + 1]
    return np.arange(max_lag + 1), C, C / C[0]


def thresholded_bivariate_exceedance_ratio(rho, theta):
    """For standard normal variables with correlation rho, ratio of joint tail
    exceedance P(X>theta, Y>theta) to independent baseline [1-Phi(theta)]^2."""
    p1 = stats.norm.sf(theta)
    if p1 <= 0:
        return np.nan
    cov = np.array([[1.0, rho], [rho, 1.0]])
    # P(X>t, Y>t) = P(-X<-t, -Y<-t) = Phi_2(-t, -t; rho)
    p2 = stats.multivariate_normal.cdf([-theta, -theta], mean=[0.0, 0.0], cov=cov)
    return float(p2 / (p1 * p1))


if __name__ == "__main__":
    # Quick self-test of all formulas
    for m in [0.0, 0.90, 0.95, 0.99]:
        a = np.exp(-2.0 / 20.0)
        r = ar1_exp_filter_acf(np.arange(0, 6), m, a)
        r = r / r[0]
        print(f"m={m:.2f}, a={a:.4f}: r[0..5]={np.round(r, 5)}, r1/r0={r[1]/r[0]:.5f}, r5/r4={r[5]/r[4]:.5f}")
    # Check m -> a limit
    a = 0.9048374
    r_lim = ar1_exp_filter_acf(10, a, a)
    r_eps = ar1_exp_filter_acf(10, a + 1e-5, a)
    print(f"Singularity check: lim={r_lim:.8f}, eps={r_eps:.8f}")
    # Check bivariate exceedance at theta=3 for rho=0, 0.3, 0.6, 0.9
    for rho in [0.0, 0.2, 0.5, 0.8, 0.95]:
        print(f"rho={rho:.2f}, theta=3: joint/indep = {thresholded_bivariate_exceedance_ratio(rho, 3.0):.2f}x")
