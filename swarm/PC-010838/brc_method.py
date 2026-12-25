"""Baseline-Relative Cross-Autocorrelation Decay Criterion (BRC) and comparators.

Implements the subsampling-invariant, colored-input-robust decision criterion
for detecting near-critical population dynamics from recorded neural activity
X of shape (T, n), along with analytical Bartlett variance calibration,
circular time-shift randomization, discrete-time causal-jump guard, split-half
cross-validated lag-asymmetry test, and comparator estimators:
  - Fixed decay-rate cutoff (xi_pop < xi_fix)
  - Univariate baseline-relative MR estimator (tau_pop / tau_0 >= kappa)
  - Univariate AR(p) temporal-RG KL divergence rate d_2 (Sooter et al., PNAS 2026)

All computations are single-threaded NumPy/SciPy (O(n T log T) via FFT).
"""

from __future__ import annotations

import numpy as np
from scipy import optimize, stats
from scipy.fft import irfft, next_fast_len, rfft
from numba import njit


@njit(cache=True)
def _sparse_acfs_and_blocks_numba(
    X: np.ndarray,
    K: int,
    L_acf: int,
    n_blocks: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact demeaned unbiased unit ACFs, c_auto, c_cross, c_pop, and block_cross
    in O(n*nnz_density*T*L) time using per-neuron CSR spike lists."""
    T, n = X.shape
    means = np.zeros(n, dtype=np.float64)
    counts = np.zeros(n, dtype=np.int64)
    for t in range(T):
        for i in range(n):
            v = X[t, i]
            if v != 0:
                means[i] += v
                counts[i] += 1
    for i in range(n):
        means[i] /= T
    mean_pop = means.sum()
    sum_m2 = float(np.sum(means * means))

    offsets = np.zeros(n + 1, dtype=np.int64)
    for i in range(n):
        offsets[i + 1] = offsets[i] + counts[i]
    tot = offsets[n]
    sp_t = np.empty(tot, dtype=np.int32)
    sp_v = np.empty(tot, dtype=np.float64)
    cur = offsets[:n].copy()
    for t in range(T):
        for i in range(n):
            v = X[t, i]
            if v != 0:
                p = cur[i]
                sp_t[p] = t
                sp_v[p] = v
                cur[i] = p + 1

    unit_acfs = np.zeros((L_acf + 1, n), dtype=np.float64)
    unit_raw = np.empty(L_acf + 1, dtype=np.float64)
    sub_lo = np.empty(L_acf + 1, dtype=np.float64)
    sub_hi = np.empty(L_acf + 1, dtype=np.float64)
    for i in range(n):
        s, e = offsets[i], offsets[i + 1]
        mi = means[i]
        sum_all = mi * T
        for k in range(L_acf + 1):
            unit_raw[k] = 0.0
            sub_lo[k] = 0.0
            sub_hi[k] = 0.0
        for p in range(s, e):
            tp = sp_t[p]
            vp = sp_v[p]
            unit_raw[0] += vp * vp
            if tp < L_acf:
                sub_lo[tp + 1] += vp
            if tp >= T - L_acf:
                sub_hi[T - tp] += vp
            q = p + 1
            while q < e:
                d = sp_t[q] - tp
                if d > L_acf:
                    break
                unit_raw[d] += vp * sp_v[q]
                q += 1
        clo = 0.0
        chi = 0.0
        for k in range(L_acf + 1):
            clo += sub_lo[k]
            chi += sub_hi[k]
            denom = float(T - k)
            unit_acfs[k, i] = (unit_raw[k] - mi * (2.0 * sum_all - clo - chi) + denom * mi * mi) / denom

    # Exact population sum autocovariance c_pop(0..K)
    A = np.empty(T, dtype=np.float64)
    for t in range(T):
        acc = 0.0
        for i in range(n):
            acc += X[t, i]
        A[t] = acc - mean_pop
    c_pop = np.empty(K + 1, dtype=np.float64)
    for k in range(K + 1):
        acc = 0.0
        lim = T - k
        for t in range(lim):
            acc += A[t] * A[t + k]
        c_pop[k] = acc / lim

    c_auto = np.empty(K + 1, dtype=np.float64)
    c_cross = np.empty(K + 1, dtype=np.float64)
    inv_nn1 = 1.0 / (n * (n - 1))
    for k in range(K + 1):
        acc = 0.0
        for i in range(n):
            acc += unit_acfs[k, i]
        ca = acc / n
        c_auto[k] = ca
        c_cross[k] = (c_pop[k] - n * ca) * inv_nn1

    # Block jackknife cross-covariance per contiguous block
    blen = T // n_blocks
    block_cross = np.zeros((n_blocks, K + 1), dtype=np.float64)
    ba = np.empty(K + 1, dtype=np.float64)
    b_lo = np.empty(K + 1, dtype=np.float64)
    b_hi = np.empty(K + 1, dtype=np.float64)
    # Maintain per-neuron cursor into sp_t to avoid rescanning
    ptrs = offsets[:n].copy()
    for b in range(n_blocks):
        t0_b = b * blen
        t1_b = t0_b + blen
        for k in range(K + 1):
            ba[k] = (blen - k) * sum_m2
        for i in range(n):
            e = offsets[i + 1]
            mi = means[i]
            p = ptrs[i]
            while p < e and sp_t[p] < t0_b:
                p += 1
            for k in range(K + 1):
                b_lo[k] = 0.0
                b_hi[k] = 0.0
            b_sum = 0.0
            while p < e and sp_t[p] < t1_b:
                tp = sp_t[p]
                vp = sp_v[p]
                b_sum += vp
                ba[0] += vp * vp
                rel = tp - t0_b
                if rel < K:
                    b_lo[rel + 1] += vp
                if tp >= t1_b - K:
                    b_hi[t1_b - tp] += vp
                q = p + 1
                while q < e and sp_t[q] < t1_b:
                    d = sp_t[q] - tp
                    if d > K:
                        break
                    ba[d] += vp * sp_v[q]
                    q += 1
                p += 1
            ptrs[i] = p
            clo = 0.0
            chi = 0.0
            for k in range(K + 1):
                clo += b_lo[k]
                chi += b_hi[k]
                ba[k] -= mi * (2.0 * b_sum - clo - chi)
        for k in range(K + 1):
            acc = 0.0
            lim = blen - k
            for t in range(t0_b, t1_b - k):
                acc += A[t] * A[t + k]
            bp = acc / lim
            block_cross[b, k] = (bp - ba[k] / lim) * inv_nn1
    return unit_acfs, c_auto, c_cross, c_pop, block_cross


def compute_all_acfs_and_blocks(
    X: np.ndarray,
    K: int,
    L_acf: int,
    n_blocks: int = 20,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute unit_acfs (L+1,n), c_auto (K+1,), c_cross (K+1,), c_pop (K+1,),
    and block_cross (B,K+1) in one pass (sparse Numba for spike counts, single-FFT otherwise)."""
    T, n = X.shape
    K = min(int(K), T - 2)
    L_acf = min(int(L_acf), T - 2)
    B = max(4, min(n_blocks, T // max(10, 4 * (K + 1))))

    if np.issubdtype(X.dtype, np.integer) and float(np.count_nonzero(X)) / max(X.size, 1) < 0.25:
        return _sparse_acfs_and_blocks_numba(np.ascontiguousarray(X), K, L_acf, B)

    # Dense single-pass FFT using next_fast_len(T + max(K, L_acf))
    Xf = np.asarray(X, dtype=np.float64)
    Xc = Xf - Xf.mean(axis=0, keepdims=True)
    max_L = max(K, L_acf)
    nfft = next_fast_len(T + max_L)
    F = rfft(Xc, n=nfft, axis=0, workers=1)
    p_u = irfft(F.real * F.real + F.imag * F.imag, n=nfft, axis=0, workers=1)[: L_acf + 1]
    denom_L = np.arange(T, T - L_acf - 1, -1, dtype=np.float64)[:, None]
    unit_acfs = p_u / denom_L
    FA = F.sum(axis=1)
    p_pop = irfft(FA.real * FA.real + FA.imag * FA.imag, n=nfft, workers=1)[: K + 1]
    denom_K = np.arange(T, T - K - 1, -1, dtype=np.float64)
    c_pop = p_pop / denom_K
    c_auto = unit_acfs[: K + 1].mean(axis=1)
    c_cross = (c_pop - n * c_auto) / (n * (n - 1))

    block_len = T // B
    nfft_b = next_fast_len(block_len + K)
    denom_b = np.arange(block_len, block_len - K - 1, -1, dtype=np.float64)
    block_cross = np.empty((B, K + 1), dtype=np.float64)
    for b in range(B):
        seg = Xc[b * block_len : (b + 1) * block_len]
        Fb = rfft(seg, n=nfft_b, axis=0, workers=1)
        FAb = Fb.sum(axis=1)
        pb = irfft(FAb.real * FAb.real + FAb.imag * FAb.imag, n=nfft_b, workers=1)[: K + 1]
        pa = irfft(np.sum(Fb.real * Fb.real + Fb.imag * Fb.imag, axis=1), n=nfft_b, workers=1)[: K + 1]
        block_cross[b] = (pb - pa) / (n * (n - 1) * denom_b)
    return unit_acfs, c_auto, c_cross, c_pop, block_cross


def compute_auto_cross_acf(X: np.ndarray, max_lag: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute unbiased mean single-neuron ACF, mean cross-covariance, and pop ACF.

    Parameters
    ----------
    X : array, shape (T, n)
        Spike counts or firing rates of n recorded neurons over T bins.
    max_lag : int
        Maximum lag K (inclusive); returns arrays of length K + 1 for k = 0..K.

    Returns
    -------
    c_auto : (K+1,) average of C_ii(k) over i = 1..n.
    c_cross : (K+1,) average of C_ij(k) over ordered pairs i != j.
    c_pop : (K+1,) autocovariance of population sum A(t) = sum_i X_i(t).
    """
    X = np.asarray(X, dtype=np.float64)
    T, n = X.shape
    if n < 2:
        raise ValueError("At least n >= 2 neurons are required for cross-covariance.")
    K = min(int(max_lag), T - 2)
    Xc = X - X.mean(axis=0, keepdims=True)
    nfft = 1 << int(np.ceil(np.log2(2 * T)))
    F = np.fft.rfft(Xc, n=nfft, axis=0)
    FA = F.sum(axis=1)
    p_pop = np.fft.irfft(FA * np.conj(FA), n=nfft)[: K + 1]
    p_auto = np.fft.irfft(np.sum(F * np.conj(F), axis=1), n=nfft)[: K + 1]
    denom = np.arange(T, T - K - 1, -1, dtype=np.float64)
    c_pop = p_pop / denom
    c_auto = p_auto / (n * denom)
    c_cross = (p_pop - p_auto) / (n * (n - 1) * denom)
    return c_auto, c_cross, c_pop


def compute_unit_acfs(X: np.ndarray, max_lag: int) -> np.ndarray:
    """Compute unbiased autocovariance C_ii(k) for each unit i, shape (K+1, n)."""
    X = np.asarray(X, dtype=np.float64)
    T, n = X.shape
    K = min(int(max_lag), T - 2)
    Xc = X - X.mean(axis=0, keepdims=True)
    nfft = 1 << int(np.ceil(np.log2(2 * T)))
    F = np.fft.rfft(Xc, n=nfft, axis=0)
    p = np.fft.irfft(F * np.conj(F), n=nfft, axis=0)[: K + 1]
    denom = np.arange(T, T - K - 1, -1, dtype=np.float64)[:, None]
    return p / denom


def _flat_top_taper(L: int) -> np.ndarray:
    """Politis-Romano trapezoidal flat-top taper on lags 0..L (1 on [0, L/2])."""
    k = np.arange(L + 1, dtype=np.float64)
    half = 0.5 * L
    w = np.ones(L + 1, dtype=np.float64)
    mask = k > half
    if np.any(mask):
        w[mask] = np.maximum(0.0, 2.0 * (1.0 - k[mask] / max(L, 1)))
    return w


def _choose_bartlett_lag(c_auto_mean: np.ndarray, T: int) -> int:
    """Data-driven truncation lag L where |rho(l)| falls below noise threshold."""
    if c_auto_mean[0] <= 0.0:
        return 1
    rho = c_auto_mean / c_auto_mean[0]
    L_cap = len(c_auto_mean) - 1
    thresh = 2.5 / np.sqrt(max(T, 1))
    # Find first run of 5 consecutive lags with |rho| < thresh (Politis-White style)
    run = 0
    for l in range(1, L_cap + 1):
        if abs(rho[l]) < thresh:
            run += 1
            if run >= 5:
                return min(L_cap, max(10, 2 * (l - 4)))
        else:
            run = 0
    return L_cap


def bartlett_cov_cross(
    unit_acfs: np.ndarray,
    T: int,
    max_k: int,
    taper: str = "flattop",
    trunc_lag: int | None = None,
) -> np.ndarray:
    """Exact unit-heterogeneous Bartlett null covariance matrix of c_cross(0..max_k).

    Under H_ind^priv (all units mutually independent, each stationary with arbitrary
    autocovariance C_ii(l)), for ordered-pair average
        c_cross(k) = (1 / (n(n-1))) sum_{i != j} C_ij(k),
    asymptotically as T -> inf:
        Cov(c_cross(k), c_cross(k')) = [1 / (n(n-1) T)] *
            [ R_off(k' - k) + R_off(k + k') ],
    where (with exact correction for i != j):
        R_off(d) = (1 / (n(n-1))) sum_{i != j} sum_{l=-L}^L C_ii(l) C_jj(l + d)
                 = [ n^2 sum_l cbar(l) cbar(l+d) - sum_i sum_l C_ii(l) C_ii(l+d) ]
                   / (n(n-1)).
    Note at k = k' = 0 the formula gives 2 R_off(0) / (n(n-1) T) = Var(c_cross(0)),
    because each unordered pair enters twice: (C_ij(0) + C_ji(0)) = 2 C_ij(0),
    Var(2 C_ij(0)) = 4 R_ij(0)/T, times (n(n-1)/2) / (n(n-1))^2 = 2/(n(n-1)T). Exact!
    """
    L_avail, n = unit_acfs.shape
    L_avail -= 1
    c_mean = unit_acfs.mean(axis=1)
    L = _choose_bartlett_lag(c_mean, T) if trunc_lag is None else min(trunc_lag, L_avail)

    if taper == "flattop":
        tw = _flat_top_taper(L)
    elif taper == "bartlett":
        tw = np.maximum(0.0, 1.0 - np.arange(L + 1, dtype=np.float64) / (L + 1))
    elif taper == "rect":
        tw = np.ones(L + 1, dtype=np.float64)
    else:
        raise ValueError(f"Unknown taper: {taper}")

    # Symmetrize lags -L..L (shape 2L+1, n)
    c_pos = unit_acfs[: L + 1] * tw[:, None]
    c_sym = np.vstack([c_pos[:0:-1], c_pos])
    c_bar = c_sym.mean(axis=1)

    nfft = 1 << int(np.ceil(np.log2(2 * len(c_sym) + 2 * max_k + 4)))
    F_bar = np.fft.rfft(c_bar, n=nfft)
    R_bar = np.fft.irfft(F_bar * np.conj(F_bar), n=nfft)

    F_u = np.fft.rfft(c_sym, n=nfft, axis=0)
    R_diag_sum = np.fft.irfft(np.sum(F_u * np.conj(F_u), axis=1), n=nfft)

    max_d = 2 * max_k
    R_off = (n * n * R_bar[: max_d + 1] - R_diag_sum[: max_d + 1]) / (n * (n - 1))
    R_off = np.maximum(R_off, 0.0) if max_d == 0 else R_off

    idx = np.arange(max_k + 1)
    d1 = np.abs(idx[:, None] - idx[None, :])
    d2 = idx[:, None] + idx[None, :]
    Sigma = (R_off[d1] + R_off[d2]) / (n * (n - 1) * T)
    # Symmetrize numerically
    Sigma = 0.5 * (Sigma + Sigma.T)
    return Sigma


def time_shift_null_cross(
    X: np.ndarray,
    K: int,
    n_shifts: int = 200,
    min_shift: int | None = None,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Circular time-shift randomization null (Calvo et al. 2026) for c_cross(0..K).

    Accumulates shifted unit traces directly into a 1D population vector A_sh(t)
    and computes only a single 1D FFT per shift (O(T log T) memory/time per shift
    instead of O(n T)). Uses sparse spike shifts for sparse integer spike counts.
    """
    X = np.asarray(X)
    T, n = X.shape
    K = min(int(K), T - 2)
    rng = np.random.default_rng(seed)
    means = X.mean(axis=0)
    mean_pop = float(means.sum())
    nfft = T  # exact circular FFT length (must equal T for wrap-around consistency)
    if min_shift is None:
        min_shift = max(1, K + 1)
    lo = min(min_shift, T // 4)
    hi = T - lo

    is_sparse_int = np.issubdtype(X.dtype, np.integer) and float(np.count_nonzero(X)) / max(X.size, 1) < 0.25
    if is_sparse_int:
        # Exact CSR spike indices per neuron
        sp_idx = []
        sp_val = []
        p_auto = np.zeros(K + 1, dtype=np.float64)
        for i in range(n):
            col = X[:, i]
            nz = np.flatnonzero(col)
            vals = col[nz].astype(np.float64)
            sp_idx.append(nz)
            sp_val.append(vals)
            xc = np.zeros(T, dtype=np.float64)
            if len(nz):
                xc[nz] = vals
            xc -= means[i]
            Fi = rfft(xc, n=nfft, workers=1)
            p_auto += irfft(Fi.real * Fi.real + Fi.imag * Fi.imag, n=nfft, workers=1)[: K + 1]
    else:
        Xc = np.asarray(X, dtype=np.float64) - means[None, :]
        F = rfft(Xc, n=nfft, axis=0, workers=1)
        p_auto = irfft(np.sum(F.real * F.real + F.imag * F.imag, axis=1), n=nfft, workers=1)[: K + 1]

    null_cross = np.empty((n_shifts, K + 1), dtype=np.float64)
    null_pop = np.empty((n_shifts, K + 1), dtype=np.float64)
    inv_nn1_T = 1.0 / (n * (n - 1) * T)
    for b in range(n_shifts):
        shifts = rng.integers(lo, hi, size=n) if hi > lo else rng.integers(0, T, size=n)
        if is_sparse_int:
            A_sh = np.full(T, -mean_pop, dtype=np.float64)
            for i in range(n):
                nz = sp_idx[i]
                if len(nz):
                    np.add.at(A_sh, (nz + shifts[i]) % T, sp_val[i])
        else:
            A_sh = np.zeros(T, dtype=np.float64)
            for i in range(n):
                s = int(shifts[i])
                if s == 0:
                    A_sh += Xc[:, i]
                else:
                    A_sh[:s] += Xc[T - s :, i]
                    A_sh[s:] += Xc[: T - s, i]
        FA = rfft(A_sh, n=nfft, workers=1)
        p_pop = irfft(FA.real * FA.real + FA.imag * FA.imag, n=nfft, workers=1)[: K + 1]
        null_pop[b] = p_pop / T
        null_cross[b] = (p_pop - p_auto) * inv_nn1_T
    return null_cross, null_pop


def fit_exp_decay_mr(
    c: np.ndarray,
    k_min: int = 1,
    k_max: int | None = None,
    weights: np.ndarray | None = None,
    m_bounds: tuple[float, float] = (1e-4, 0.9995),
) -> tuple[float, float, float]:
    """Subsampling-invariant profile least-squares fit c(k) ~ A * m^k on k_min..k_max.

    Solves min_{m, A >= 0} sum_k w_k (c(k) - A m^k)^2 exactly by profiling out A
    and searching m via bounded scalar optimization on a coarse grid + Brent polish.
    Handles noisy negative tail values without log-domain bias or NaNs.

    Returns
    -------
    m_hat : fitted decay factor per bin.
    A_hat : fitted amplitude at lag 0 (extrapolated).
    rss : weighted residual sum of squares.
    """
    if k_max is None:
        k_max = len(c) - 1
    k_max = min(k_max, len(c) - 1)
    y = np.asarray(c[k_min : k_max + 1], dtype=np.float64)
    lags = np.arange(k_min, k_max + 1, dtype=np.float64)
    if weights is None:
        w = np.ones_like(y)
    else:
        w = np.asarray(weights, dtype=np.float64)
    wy = w * y

    def obj(m: float) -> float:
        g = m ** lags
        denom = float(np.dot(w, g * g))
        if denom <= 0.0:
            return float(np.dot(w, y * y))
        A = max(0.0, float(np.dot(wy, g)) / denom)
        r = y - A * g
        return float(np.dot(w, r * r))

    # Coarse grid covering both fast m and near-critical m -> 1
    lo, hi = m_bounds
    grid = np.unique(np.concatenate([
        np.linspace(lo, 0.85, 60),
        1.0 - np.geomspace(0.15, max(1.0 - hi, 1e-5), 80),
    ]))
    grid = grid[(grid >= lo) & (grid <= hi)]
    vals = np.array([obj(float(m)) for m in grid])
    i_best = int(np.argmin(vals))
    a_br = float(grid[max(0, i_best - 1)])
    b_br = float(grid[min(len(grid) - 1, i_best + 1)])
    res = optimize.minimize_scalar(obj, bounds=(a_br, b_br), method="bounded", options={"xatol": 1e-6})
    m_hat = float(res.x)
    g = m_hat ** lags
    denom = float(np.dot(w, g * g))
    A_hat = max(0.0, float(np.dot(wy, g)) / denom) if denom > 0.0 else 0.0
    rss = float(res.fun)
    return m_hat, A_hat, rss


def block_cross_jackknife(
    X: np.ndarray,
    max_lag: int,
    n_blocks: int = 20,
) -> tuple[np.ndarray, np.ndarray]:
    """Delete-1 contiguous block jackknife mean & covariance of c_cross(0..K).

    Returns
    -------
    c_cross_full : (K+1,) full-sample estimate.
    jk_cov : (K+1, K+1) jackknife covariance estimate for c_cross(0..K).
    jk_curves : (n_blocks, K+1) leave-one-block-out curves.
    """
    X = np.asarray(X, dtype=np.float64)
    T, n = X.shape
    K = min(int(max_lag), T - 2)
    B = max(4, min(n_blocks, T // max(10, 4 * (K + 1))))
    block_len = T // B
    T_use = B * block_len
    Xc = X[:T_use] - X[:T_use].mean(axis=0, keepdims=True)
    # Compute block-level sum of lag products (interior of each block) for fast exact JK
    # Note: for block b, we compute numerator of c_cross(k) using FFT of block b.
    # Boundary terms across blocks are O(B*K/T) << 1 when block_len >> K.
    nfft = 1 << int(np.ceil(np.log2(2 * block_len)))
    denom = np.arange(block_len, block_len - K - 1, -1, dtype=np.float64)
    block_cross = np.empty((B, K + 1), dtype=np.float64)
    for b in range(B):
        seg = Xc[b * block_len : (b + 1) * block_len]
        F = np.fft.rfft(seg, n=nfft, axis=0)
        FA = F.sum(axis=1)
        p_pop = np.fft.irfft(FA * np.conj(FA), n=nfft)[: K + 1]
        p_auto = np.fft.irfft(np.sum(F * np.conj(F), axis=1), n=nfft)[: K + 1]
        block_cross[b] = (p_pop - p_auto) / (n * (n - 1) * denom)
    return block_cross


def jackknife_m_and_causal_se(
    X: np.ndarray,
    k_min: int,
    k_max: int,
    n_blocks: int = 20,
    m_bounds: tuple[float, float] = (1e-4, 0.9995),
    weights: np.ndarray | None = None,
) -> dict:
    """Block-level estimates and SEs for m_cross, tau_cross, and D_causal = c(1)-c(0)."""
    block_cross = block_cross_jackknife(X, max_lag=max(k_max, 2), n_blocks=n_blocks)
    B = block_cross.shape[0]
    block_sum = block_cross.sum(axis=0)
    loo_cross = (block_sum[None, :] - block_cross) / (B - 1)

    m_loo = np.empty(B, dtype=np.float64)
    tau_loo = np.empty(B, dtype=np.float64)
    for b in range(B):
        mb, _, _ = fit_exp_decay_mr(loo_cross[b], k_min=k_min, k_max=k_max, weights=weights, m_bounds=m_bounds)
        m_loo[b] = mb
        tau_loo[b] = -1.0 / np.log(mb)

    se_m = float(np.sqrt((B - 1) / B * np.sum((m_loo - m_loo.mean()) ** 2)))
    se_tau = float(np.sqrt((B - 1) / B * np.sum((tau_loo - tau_loo.mean()) ** 2)))

    D_blocks = block_cross[:, 1] - block_cross[:, 0]
    D_mean = float(D_blocks.mean())
    se_D = float(D_blocks.std(ddof=1) / np.sqrt(B))

    # Block SE for Q_2 = c(1)^2 / (c(0) c(2)) is optional diagnostic
    return {
        "B": B,
        "se_m_bins": se_m,
        "se_tau_bins": se_tau,
        "D_causal_blk": D_mean,
        "se_D_causal": se_D,
        "Z_causal_blk": D_mean / se_D if se_D > 0 else 0.0,
        "block_cross": block_cross,
    }


def cv_lag_asymmetry(
    X: np.ndarray,
    lags: tuple[int, ...] = (1, 2, 3),
    gap: int | None = None,
    n_subpairs: int | None = None,
    seed: int = 0,
) -> dict:
    """Split-half cross-validated directed lag-asymmetry statistic A_CV.

    Splits recording into two halves separated by a buffer `gap`, computes the
    antisymmetric cross-covariance matrix D^(h)_ij(k) = C^(h)_ij(k) - C^(h)_ji(k)
    for h = 1, 2, and evaluates:
        A_CV = (1 / |P|) sum_{(i<j) in P} sum_{k in lags} D^(1)_ij(k) D^(2)_ij(k).

    Under ANY time-reversible process (private colored input of any tau_in,
    simultaneous shared colored input of any tau_in, or symmetric coupling),
    E[A_CV] = 0. Under directed/non-reciprocal recurrent coupling, E[A_CV] > 0.
    Uses unit-pair-wise variance across unordered pairs (and optional subsampling
    of pairs when n is very large to stay fast).
    """
    X = np.asarray(X, dtype=np.float64)
    T, n = X.shape
    max_k = max(lags)
    if gap is None:
        gap = max(10, min(T // 20, 20 * max_k))
    half_len = (T - gap) // 2
    if half_len < 4 * max_k + 10:
        return {"A_CV": 0.0, "se_A_CV": np.inf, "Z_asym": 0.0, "n_pairs": 0}

    X1 = X[:half_len] - X[:half_len].mean(axis=0, keepdims=True)
    X2 = X[half_len + gap : 2 * half_len + gap] - X[half_len + gap : 2 * half_len + gap].mean(axis=0, keepdims=True)

    # Compute full n x n cross-cov matrices at specified lags: C[k]_ij = (1/(L-k)) sum_t X_i(t) X_j(t+k)
    # Using BLAS matrix multiplies (fast for n <= 200; subsample neurons if n > 120).
    max_n = 120
    if n > max_n:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(n, size=max_n, replace=False))
        X1 = X1[:, idx]
        X2 = X2[:, idx]
        m_n = max_n
    else:
        m_n = n

    iu, ju = np.triu_indices(m_n, k=1)
    pair_prod = np.zeros(len(iu), dtype=np.float64)
    # Also track total squared energy in half 1 for normalized asymmetry index
    asym_e = 0.0
    sym_e = 0.0
    for k in lags:
        L = half_len - k
        C1 = (X1[:L].T @ X1[k:]) / L
        C2 = (X2[:L].T @ X2[k:]) / L
        D1 = C1[iu, ju] - C1[ju, iu]
        D2 = C2[iu, ju] - C2[ju, iu]
        S1 = C1[iu, ju] + C1[ju, iu]
        pair_prod += D1 * D2
        asym_e += float(np.mean(D1 * D2))
        sym_e += float(np.mean(S1 * (C2[iu, ju] + C2[ju, iu])))

    # Standard error: pair_prod entries share neurons, so use jackknife-over-neurons!
    A_cv = float(pair_prod.mean())
    # Exact neuron-level leave-one-out on pair matrix
    mat = np.zeros((m_n, m_n), dtype=np.float64)
    mat[iu, ju] = pair_prod
    mat[ju, iu] = pair_prod
    tot_sum = float(pair_prod.sum())
    row_sums = mat.sum(axis=1)
    n_pairs_loo = (m_n - 1) * (m_n - 2) / 2.0
    if m_n >= 4:
        loo = (tot_sum - row_sums) / n_pairs_loo
        se_A = float(np.sqrt((m_n - 1) / m_n * np.sum((loo - loo.mean()) ** 2)))
    else:
        se_A = float(pair_prod.std(ddof=1) / np.sqrt(len(pair_prod))) if len(pair_prod) > 1 else np.inf

    Z_asym = A_cv / se_A if se_A > 0 else 0.0
    asym_frac = asym_e / (asym_e + sym_e) if (asym_e + sym_e) > 1e-18 else 0.0
    return {
        "A_CV": A_cv,
        "se_A_CV": se_A,
        "Z_asym": float(Z_asym),
        "asym_frac": float(asym_frac),
        "n_pairs": int(len(iu)),
        "n_units_used": int(m_n),
    }


def compute_d2_ar(
    x: np.ndarray,
    order: int = 8,
    n_freq: int = 256,
) -> float:
    """Univariate AR(p) temporal-RG KL divergence rate d_2 (Sooter et al., PNAS 2026).

    Implements Eqs. (2)-(3) and Sec. 1.3 of PMC13732201:
      - Fit AR(p) via Yule-Walker to autocovariances C(0..p).
      - g_A(w) = |1 - sum_{j=1}^p phi_j e^{-i j w}|^2 / (2 pi sigma_A^2).
      - Minimize J(A || B) = (1 / 4pi) int_{-pi}^pi [ln(g_A/g_B) + g_B/g_A - 1] dw
        (in bits: divide by ln 2) over critical AR(p) models B satisfying sum_j phi_j^B = 1
        (the beta = 2 fixed-point basin) and optimal sigma_B^2 (solved analytically!).
    Note: for any fixed phi^B, optimizing sigma_B^2 sets mean(g_B/g_A) = 1? Wait:
    g_B = |H_B|^2 / s_B^2, so d/d(s_B^2) [ -ln(s_B^2) + (1/s_B^2) mean(|H_B|^2/g_A) ] = 0
    Wait: J(A||B) = (1/4pi) int [ln(g_A) - ln(|H_B|^2) + ln(s_B^2) + |H_B|^2/(s_B^2 g_A) - 1] dw,
    so optimal s_B^2 = (1/2pi) int |H_B(w)|^2 / g_A(w) dw, which reduces J to:
      min_{sum phi_B = 1} (1 / 4pi ln 2) int_{-pi}^pi ln(g_A(w) / g_B^*(w)) dw  Wait:
    check sign! int [ln(g_A / g_B) + g_B/g_A - 1] = int [ln(g_A) - ln(|H_B|^2) + ln s_B^2],
    since mean(g_B/g_A) = 1 at optimum! And by Szego's theorem, for any causal stable AR(p),
    (1/2pi) int_{-pi}^pi ln|1 - sum phi_j e^{-ijw}|^2 dw = 0!
    WHOA! Let's check that! (1/2pi) int ln|1 - phi(z)|^2 = 0 for all stable (and marginally
    stable unit-root) AR(p) models!
    So optimal J(A || B) = (1 / (2 ln 2)) ln(s_B^2 / s_A^2) = (1 / (2 ln 2)) ln( mean_w |1-phi_B(w)|^2 / |1-phi_A(w)|^2 )!
    """
    x = np.asarray(x, dtype=np.float64)
    x = x - x.mean()
    T = len(x)
    p = int(order)
    # Yule-Walker with biased autocovariance guarantees positive-definite Toeplitz matrix
    nfft = 1 << int(np.ceil(np.log2(2 * T)))
    F = np.fft.rfft(x, n=nfft)
    ac = np.fft.irfft(F * np.conj(F), n=nfft)[: p + 1] / T
    if ac[0] <= 0:
        return 0.0
    from scipy.linalg import solve_toeplitz
    phi_A = solve_toeplitz(ac[:p], ac[1 : p + 1])
    sigma2_A = max(1e-15, float(ac[0] - np.dot(ac[1 : p + 1], phi_A)))

    # Evaluate on midpoint quadrature grid on (0, pi) (excluding w=0 singularity handled cleanly)
    w = np.linspace(0.5, n_freq - 0.5, n_freq) * (np.pi / n_freq)
    j = np.arange(1, p + 1, dtype=np.float64)[:, None]
    E = np.exp(-1j * j * w[None, :])  # (p, n_freq)
    H_A = 1.0 - phi_A @ E
    abs2_HA = np.maximum(np.abs(H_A) ** 2, 1e-18)

    # Parameterize phi_B with sum(phi_B) = 1: let phi_B[p-1] = 1 - sum_{k<p-1} phi_B[k]
    # For p == 1, phi_B = [1.0] is unique!
    if p == 1:
        H_B = 1.0 - E[0]
        ratio = float(np.mean(np.abs(H_B) ** 2 / abs2_HA))
        return float(max(0.0, 0.5 * np.log(ratio) / np.log(2.0)))

    # For p >= 2, notice mean_w |1 - phi_B @ E|^2 / |H_A|^2 is an EXACT QUADRATIC in phi_B!
    # Minimize phi_B^T M phi_B - 2 b^T phi_B + c subject to 1^T phi_B = 1!
    # Wait: verify! |1 - sum phi_j E_j|^2 = |1 - sum phi_j E_j|^2 is strictly convex quadratic!
    # So the global minimum over the hyperplane sum(phi_B) = 1 (without stability constraint,
    # and we verify unit-root stability; if unstable, SLSQP with constraint) is CLOSED FORM!
    # Note: in Sooter et al. (2026), J(A||B) uses g_A/g_B + g_B/g_A - 1 which equals
    # J(A||B) = (1/4pi) int [ln(g_A/g_B) + g_B/g_A - 1] dw; check both Szego & direct integral!
    inv_HA2 = 1.0 / abs2_HA
    M = np.real((E * inv_HA2[None, :]) @ np.conj(E.T)) / n_freq
    M = 0.5 * (M + M.T) + 1e-14 * np.eye(p)
    b = np.real(E @ inv_HA2) / n_freq
    c0 = float(np.mean(inv_HA2))

    # Closed-form KKT solution for min (phi^T M phi - 2 b^T phi + c0) s.t. 1^T phi = 1
    ones = np.ones(p)
    Minv_b = np.linalg.solve(M, b)
    Minv_1 = np.linalg.solve(M, ones)
    lam = (1.0 - float(ones @ Minv_b)) / float(ones @ Minv_1)
    phi_B = Minv_b + lam * Minv_1

    # Check that all roots of 1 - sum phi_B[j] z^{j+1} = 0 lie on/outside unit circle (|z| >= 1-1e-6)
    coeffs = np.concatenate([-phi_B[::-1], [1.0]])
    roots = np.roots(coeffs)
    if np.min(np.abs(roots)) < 1.0 - 1e-4:
        # Fallback: compute exact objective directly with scipy SLSQP (rarely triggered)
        def _obj_direct(th):
            pb = np.append(th, 1.0 - th.sum())
            # Penalize unstable roots softly via full KL integral (which handles Szego automatically)
            HB = 1.0 - pb @ E
            abs2_HB = np.maximum(np.abs(HB) ** 2, 1e-18)
            s2B = float(np.mean(abs2_HB * inv_HA2))
            gA = abs2_HA / sigma2_A
            gB = abs2_HB / max(s2B, 1e-18)
            return float(0.5 * np.mean(np.log(gA / gB) + gB / gA - 1.0) / np.log(2.0))

        # Project from AR(1) random walk start
        th0 = np.zeros(p - 1)
        th0[0] = 1.0
        res = optimize.minimize(_obj_direct, th0, method="BFGS")
        return float(max(0.0, res.fun))

    HB = 1.0 - phi_B @ E
    abs2_HB = np.maximum(np.abs(HB) ** 2, 1e-18)
    s2_ratio = float(np.mean(abs2_HB * inv_HA2))
    # Direct KL divergence rate evaluation (in bits/bin)
    # Note: for stable AR(p), int ln(abs2_HA / abs2_HB) dw == 0 by Szego's theorem.
    d2 = 0.5 * np.log(max(s2_ratio, 1.0)) / np.log(2.0)
    return float(max(0.0, d2))


def brc_decision(
    X: np.ndarray,
    dt: float,
    tau_0: float,
    kappa: float = 4.0,
    alpha_cross: float = 0.025,
    alpha_tau: float = 0.025,
    alpha_causal: float = 0.025,
    alpha_asym: float = 0.025,
    guard: str = "none",
    K: int | None = None,
    n_blocks: int = 20,
    use_timeshift: bool = False,
    n_shifts: int = 200,
    seed: int = 0,
    tau_test_mode: str = "point",
    kappa_null: float | None = None,
) -> dict:
    """Apply the Baseline-Relative Cross-Autocorrelation Decay Criterion (BRC).

    Parameters
    ----------
    X : (T, n) array of spike counts or rates.
    dt : bin width (same time units as tau_0, e.g., ms or bins=1.0).
    tau_0 : noncritical baseline autocorrelation decay timescale (same units as dt).
    kappa : target slowing ratio tau / tau_0 defining near-critical dynamics.
    guard : 'none' (private colored-noise robust only),
            'causal' (+ Gate 3a D_causal > 0 against shared input at synaptic-delay binning),
            'asym' (+ Gate 3b split-half lag asymmetry A_CV > 0 for directed networks),
            'both' (Gates 1, 2, 3a, 3b).
    tau_test_mode : 'point' checks R_tau_cross >= kappa;
                    'se' checks (tau_cross - kappa_null * tau_0) / SE(tau_cross) >= z_{1-alpha_tau}.
    kappa_null : null slowing ratio for 'se' mode (defaults to kappa).
    """
    X = np.asarray(X, dtype=np.float64)
    T, n = X.shape
    m_0 = float(np.exp(-dt / tau_0))
    tau_star = kappa * tau_0
    m_star = float(np.exp(-dt / tau_star))

    # Baseline-relative adaptive lag window K
    if K is None:
        K = int(np.clip(round(2.5 * tau_star / dt), 10, max(12, T // 25)))
    L_acf = min(T // 8, max(K + 20, int(10 * tau_star / dt)))

    unit_acfs, c_auto, c_cross, c_pop, block_cross = compute_all_acfs_and_blocks(
        X, K=K, L_acf=L_acf, n_blocks=n_blocks
    )

    # Gate 1: colored-noise-calibrated cross-reverberation test (matched exponential weights)
    w = m_star ** np.arange(0, K, dtype=np.float64)
    S_X = float(np.dot(w, c_cross[1 : K + 1]))

    if use_timeshift:
        null_c, _ = time_shift_null_cross(X, K=K, n_shifts=n_shifts, seed=seed)
        null_S = null_c[:, 1 : K + 1] @ w
        se_S = float(null_S.std(ddof=1))
        Z_cross = S_X / se_S if se_S > 0 else 0.0
        p_cross = float((1.0 + np.sum(null_S >= S_X)) / (n_shifts + 1.0))
    else:
        Sigma = bartlett_cov_cross(unit_acfs, T=T, max_k=K, taper="flattop")
        Sigma_sub = Sigma[1 : K + 1, 1 : K + 1]
        var_S = float(w @ Sigma_sub @ w)
        se_S = float(np.sqrt(max(var_S, 0.0)))
        Z_cross = S_X / se_S if se_S > 0 else 0.0
        p_cross = float(stats.norm.sf(Z_cross))

    pass_cross = bool(p_cross <= alpha_cross) if use_timeshift else bool(Z_cross >= stats.norm.ppf(1.0 - alpha_cross))

    # Gate 2: baseline-relative decay ratio from cross-autocorrelation (k >= 1)
    # Use a slightly extended cap when fitting very slow decay, keeping noise damped
    m_cross, A_cross, _ = fit_exp_decay_mr(c_cross, k_min=1, k_max=K, m_bounds=(1e-4, 0.9998))
    tau_cross = -dt / np.log(m_cross)
    xi_cross = 1.0 / tau_cross
    R_tau_cross = tau_cross / tau_0

    # Block jackknife for SE(m_cross), SE(tau_cross), and D_causal = c_cross(1) - c_cross(0)
    B = block_cross.shape[0]
    block_sum = block_cross.sum(axis=0)
    loo_cross = (block_sum[None, :] - block_cross) / (B - 1)
    m_loo = np.empty(B, dtype=np.float64)
    tau_loo = np.empty(B, dtype=np.float64)
    for b in range(B):
        mb, _, _ = fit_exp_decay_mr(loo_cross[b], k_min=1, k_max=K, m_bounds=(1e-4, 0.9998))
        m_loo[b] = mb
        tau_loo[b] = -1.0 / np.log(mb)
    se_m_cross = float(np.sqrt((B - 1) / B * np.sum((m_loo - m_loo.mean()) ** 2)))
    se_tau_cross = float(np.sqrt((B - 1) / B * np.sum((tau_loo - tau_loo.mean()) ** 2))) * dt
    D_blocks = block_cross[:, 1] - block_cross[:, 0]
    se_D = float(D_blocks.std(ddof=1) / np.sqrt(B))
    jk = {"B": B}
    D_causal = float(c_cross[1] - c_cross[0])
    Q_cross = float(c_cross[1] / c_cross[0]) if abs(c_cross[0]) > 1e-18 else np.nan
    # Use full-sample D_causal over block-mean SE
    Z_causal = D_causal / se_D if se_D > 0 else 0.0
    # Student-t critical value with B-1 df for D_causal (more accurate for moderate B)
    pass_causal = bool(Z_causal >= stats.t.ppf(1.0 - alpha_causal, df=max(jk["B"] - 1, 1)))

    kn = kappa if kappa_null is None else kappa_null
    if tau_test_mode == "se":
        Z_tau = (tau_cross - kn * tau_0) / se_tau_cross if se_tau_cross > 0 else 0.0
        pass_tau = bool(Z_tau >= stats.norm.ppf(1.0 - alpha_tau))
    else:
        Z_tau = (tau_cross - kn * tau_0) / se_tau_cross if se_tau_cross > 0 else 0.0
        pass_tau = bool(R_tau_cross >= kappa)

    # Optional Gate 3b: directed lag asymmetry (for coarse bins & directed networks)
    if guard in ("asym", "both"):
        asym_res = cv_lag_asymmetry(X, lags=(1, 2, 3), seed=seed)
        Z_asym = asym_res["Z_asym"]
        pass_asym = bool(Z_asym >= stats.norm.ppf(1.0 - alpha_asym))
    else:
        asym_res = {"A_CV": np.nan, "se_A_CV": np.nan, "Z_asym": np.nan, "asym_frac": np.nan}
        Z_asym = np.nan
        pass_asym = True

    if guard == "none":
        decision = pass_cross and pass_tau
    elif guard == "causal":
        decision = pass_cross and pass_tau and pass_causal
    elif guard == "asym":
        decision = pass_cross and pass_tau and pass_asym
    elif guard == "both":
        decision = pass_cross and pass_tau and pass_causal and pass_asym
    else:
        raise ValueError(f"Unknown guard: {guard}")

    # Univariate population MR comparator (same lag window K)
    m_pop, A_pop, _ = fit_exp_decay_mr(c_pop, k_min=1, k_max=K, m_bounds=(1e-4, 0.9998))
    tau_pop = -dt / np.log(m_pop)
    xi_pop = 1.0 / tau_pop
    R_tau_pop = tau_pop / tau_0

    return {
        "decision": bool(decision),
        "pass_cross": pass_cross,
        "pass_tau": pass_tau,
        "pass_causal": pass_causal,
        "pass_asym": pass_asym,
        "Z_cross": float(Z_cross),
        "p_cross": float(p_cross),
        "S_X": float(S_X),
        "se_S": float(se_S),
        "m_cross": float(m_cross),
        "se_m_cross": float(se_m_cross),
        "tau_cross": float(tau_cross),
        "se_tau_cross": float(se_tau_cross),
        "xi_cross": float(xi_cross),
        "R_tau_cross": float(R_tau_cross),
        "Z_tau": float(Z_tau),
        "A_cross": float(A_cross),
        "D_causal": D_causal,
        "se_D": float(se_D),
        "Z_causal": float(Z_causal),
        "Q_cross": Q_cross,
        "A_CV": asym_res["A_CV"],
        "Z_asym": float(Z_asym) if np.isfinite(Z_asym) else np.nan,
        "asym_frac": asym_res["asym_frac"],
        "m_pop": float(m_pop),
        "tau_pop": float(tau_pop),
        "xi_pop": float(xi_pop),
        "R_tau_pop": float(R_tau_pop),
        "K": int(K),
        "m_0": m_0,
        "m_star": m_star,
        "c_auto_0": float(c_auto[0]),
        "c_cross_0": float(c_cross[0]),
        "c_cross_1": float(c_cross[1]),
    }
