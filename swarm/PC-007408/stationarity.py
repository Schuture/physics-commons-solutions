"""Uniform equilibration and stationarity testing utilities for 1D NRCH trajectories.

Implements a single pre-specified Heidelberger-Welch (1983) step-down equilibration rule
applied identically to every trajectory:
  - Test candidate burn-in start times t0 = f * T for f in (0.1, 0.2, 0.3, 0.4, 0.5),
    requiring minimum stationary window W = T - t0 >= 40000.
  - Select the earliest t0 for which [t0, T] passes ALL criteria simultaneously on BOTH
    droplet density rho(t) = n(t)/L and threshold-free spectral wavenumber k_mean(t):
      (i)  Heidelberger-Welch Cramer-von Mises (CvM) statistic <= 0.4614 (alpha = 0.05),
           using second-half Madras-Sokal (c = 5) long-run variance S_2(0).
      (ii) Autocorrelation-adjusted split-half |z| <= 1.96 (alpha = 0.05), using
           SE = max(SE_Sokal, SE_block_5) on each half.
      (iii) Effective sample size N_eff = M / (2 * tau_int) >= 10 on both observables
            and at least 15 droplet-count transitions in [t0, T].
  - If no candidate window passes, flag the trajectory as unconverged (pass = False).
"""
import csv
import gzip
import numpy as np

CVM_CRIT_005 = 0.4614  # Asymptotic 95th percentile of int_0^1 B(s)^2 ds
CVM_CRIT_001 = 0.7435  # Asymptotic 99th percentile


def load_timeseries(path):
    """Load nrch1d CSV (plain or .gz) into a dict of 1D float numpy arrays."""
    opener = gzip.open if path.endswith('.gz') else open
    cols = {}
    with opener(path, 'rt', newline='') as f:
        reader = csv.reader(f)
        header = next(reader)
        buf = [[] for _ in header]
        for row in reader:
            if not row:
                continue
            for j, val in enumerate(row):
                buf[j].append(float(val))
        for name, arr in zip(header, buf):
            cols[name] = np.asarray(arr, dtype=float)
    return cols


def sokal_tau_int(x, c=5.0):
    """Madras-Sokal (1988) automatic windowing estimator of tau_int (in sample steps).
    Convention: Var(mean) = (2 * tau_int / M) * Var(x), N_eff = M / (2 * tau_int)."""
    x = np.asarray(x, dtype=float)
    M = len(x)
    if M < 10:
        return 0.5, 0
    xc = x - x.mean()
    var = float(np.dot(xc, xc) / M)
    if var <= 1e-18:
        return 0.5, 0
    nfft = 1 << (2 * M - 1).bit_length()
    f = np.fft.rfft(xc, n=nfft)
    acf = np.fft.irfft(f * np.conj(f), n=nfft)[:M] / (M * var)
    tau = 0.5
    W_sel = 0
    max_w = M // 2
    for h in range(1, max_w):
        tau += acf[h]
        W_sel = h
        if tau <= 0.0:
            tau = 0.5
            break
        if h >= c * tau:
            break
    return float(max(0.5, tau)), int(W_sel)


def block_se(x, n_blocks=10):
    """Standard error of the mean from non-overlapping block means."""
    x = np.asarray(x, dtype=float)
    M = len(x)
    if M < 2 * n_blocks:
        return float(np.std(x, ddof=1) / np.sqrt(max(1, M)))
    blen = M // n_blocks
    bmeans = x[:blen * n_blocks].reshape(n_blocks, blen).mean(axis=1)
    return float(np.std(bmeans, ddof=1) / np.sqrt(n_blocks))


def long_run_var_sokal(x, c=5.0):
    """Long-run variance S(0) = 2 * tau_int * Var(x)."""
    x = np.asarray(x, dtype=float)
    var = float(np.var(x, ddof=1)) if len(x) > 1 else 0.0
    tau, W = sokal_tau_int(x, c=c)
    return 2.0 * tau * var, tau, W


def cvm_heidelberger_welch(x, c=5.0):
    """Heidelberger-Welch (1983) Cramer-von Mises statistic with second-half S(0)."""
    x = np.asarray(x, dtype=float)
    M = len(x)
    half = M // 2
    s0_half, _, _ = long_run_var_sokal(x[half:], c=c)
    _, tau_full, _ = long_run_var_sokal(x, c=c)
    if s0_half <= 1e-18:
        return float(np.inf), float(tau_full)
    bridge = np.cumsum(x - x.mean()) / np.sqrt(M * s0_half)
    return float(np.mean(bridge ** 2)), float(tau_full)


def split_half_z(x, c=5.0, n_blocks=5):
    """Split-half z-score with conservative SE = max(SE_sokal, SE_block) on each half."""
    x = np.asarray(x, dtype=float)
    h = len(x) // 2
    x1, x2 = x[:h], x[h:2 * h]
    s0_1, _, _ = long_run_var_sokal(x1, c=c)
    s0_2, _, _ = long_run_var_sokal(x2, c=c)
    se1 = max(np.sqrt(s0_1 / len(x1)), block_se(x1, n_blocks=n_blocks))
    se2 = max(np.sqrt(s0_2 / len(x2)), block_se(x2, n_blocks=n_blocks))
    denom = np.sqrt(se1 ** 2 + se2 ** 2)
    if denom <= 1e-18:
        return 0.0 if abs(x1.mean() - x2.mean()) <= 1e-18 else float(np.inf)
    return float((x1.mean() - x2.mean()) / denom)


def test_window(ts, L, t0, t1=None, cvm_crit=CVM_CRIT_005, z_crit=1.96, neff_min=10.0, min_trans=15):
    """Evaluate stationarity diagnostics on [t0, t1] for rho=n/L and k_mean."""
    t = ts['t']
    if t1 is None:
        t1 = float(t[-1])
    mask = (t >= t0 - 1e-9) & (t <= t1 + 1e-9)
    M = int(np.sum(mask))
    if M < 200:
        return {'pass': False, 'reason': 'too_short', 'M': M, 't0': float(t0), 't1': float(t1), 'W': float(t1 - t0)}
    t_sub = t[mask]
    dt_s = float(np.median(np.diff(t_sub)))
    n_arr = ts['n_drops'][mask]
    rho = n_arr / L
    km = ts['k_mean'][mask]
    pol = ts['polar'][mask]
    n_trans = int(np.sum(np.diff(n_arr) != 0))

    cvm_rho, tau_rho = cvm_heidelberger_welch(rho)
    cvm_k, tau_k = cvm_heidelberger_welch(km)
    z_rho = split_half_z(rho)
    z_k = split_half_z(km)

    neff_rho = M / (2.0 * tau_rho)
    neff_k = M / (2.0 * tau_k)

    s0_rho, _, _ = long_run_var_sokal(rho)
    se_rho_sokal = float(np.sqrt(s0_rho / M))
    se_rho_blk = block_se(rho, n_blocks=10)
    se_rho = max(se_rho_sokal, se_rho_blk)

    s0_k, _, _ = long_run_var_sokal(km)
    se_k = max(float(np.sqrt(s0_k / M)), block_se(km, n_blocks=10))
    se_pol = max(float(np.sqrt(long_run_var_sokal(pol)[0] / M)), block_se(pol, n_blocks=10))

    passed = (
        cvm_rho <= cvm_crit and cvm_k <= cvm_crit and
        abs(z_rho) <= z_crit and abs(z_k) <= z_crit and
        neff_rho >= neff_min and neff_k >= neff_min and
        n_trans >= min_trans
    )
    mean_n = float(n_arr.mean())
    std_n = float(n_arr.std(ddof=0))
    mean_rho = float(rho.mean())
    mean_k = float(km.mean())
    vals, cnts = np.unique(n_arr.astype(int), return_counts=True)
    hist = {str(int(v)): int(c) for v, c in zip(vals, cnts)}
    return {
        'pass': bool(passed),
        't0': float(t0), 't1': float(t1), 'W': float(t1 - t0), 'M': M,
        'mean_n': mean_n, 'se_n': float(se_rho * L), 'std_n': std_n,
        'rho_n': mean_rho, 'se_rho_n': se_rho,
        'se_rho_sokal': se_rho_sokal, 'se_rho_blk': se_rho_blk,
        'lam_inv_rho': float(L / mean_n) if mean_n > 0 else float(np.inf),
        'k_mean': mean_k, 'se_k_mean': se_k,
        'lam_k': float(2.0 * np.pi / mean_k) if mean_k > 0 else float(np.inf),
        'mean_pol': float(pol.mean()), 'se_pol': se_pol,
        'mean_abspol': float(np.abs(pol).mean()),
        'n_trans': n_trans,
        'cvm_rho': float(cvm_rho), 'cvm_k': float(cvm_k),
        'z_rho': float(z_rho), 'z_k': float(z_k),
        'tau_rho_phys': float(tau_rho * dt_s), 'tau_k_phys': float(tau_k * dt_s),
        'neff_rho': float(neff_rho), 'neff_k': float(neff_k),
        'max_drift_phi': float(np.max(np.abs(ts['mean_phi']))),
        'max_drift_psi': float(np.max(np.abs(ts['mean_psi']))),
        'hist': hist,
    }


def select_stationary_window(ts, L, fracs=(0.1, 0.2, 0.3, 0.4, 0.5), min_W=40000.0, **kwargs):
    """Apply the Heidelberger-Welch step-down rule uniformly to a trajectory."""
    T = float(ts['t'][-1])
    last_res = None
    for f in fracs:
        t0 = f * T
        if T - t0 < min_W - 1e-6:
            continue
        res = test_window(ts, L, t0, T, **kwargs)
        res['burn_frac'] = float(f)
        last_res = res
        if res['pass']:
            return res
    if last_res is None:
        last_res = test_window(ts, L, 0.5 * T, T, **kwargs)
        last_res['burn_frac'] = 0.5
        last_res['pass'] = False
    return last_res
