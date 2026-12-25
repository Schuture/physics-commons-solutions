"""Fast single-threaded neural network and colored-input simulators (Numba JIT).

Model families (all with explicit, independently tunable parameters):
  1. Homogeneous Poisson branching network B(N, m, mu):
     Each spike triggers Poisson(m) offspring routed uniformly over N neurons
     (with optional self-loops excluded), plus external Poisson drive h = (1-m) mu.
  2. Sparse directed Erdos-Renyi branching network B_ER(N, K, m, mu):
     Each neuron connects to K random distinct postsynaptic targets with weight m/K
     (asymmetric graph W_ij != W_ji, Perron spectral radius = m).
  3. Continuous-time linear rate (multivariate OU) network:
     - Symmetric all-to-all (Model A)
     - Random asymmetric directed (W_ij ~ N(0, 1/N))
  4. Uncoupled neurons with private colored input U_priv:
     - Gaussian AR(1)/OU rate neurons
     - Doubly-stochastic Poisson (Cox) neurons driven by Gamma/clipped-OU rate
     - Independent single-neuron self-branching Poisson processes (exact variance/burst match!)
  5. Uncoupled neurons with shared (common latent) colored input U_shared:
     - Unfiltered common OU rate + Poisson spiking (exact Cox process)
     - Membrane-filtered common OU input (exact Theorem 2 twin of symmetric OU!)
     - Delay-jittered shared colored input
  6. Subcritical coupled branching network + slow shared colored input (B + U_shared).
"""

from __future__ import annotations

import numpy as np
from numba import njit


@njit(cache=True)
def _sim_branching_sub_numba(
    N: int,
    n_rec: int,
    m: float,
    mu: float,
    T: int,
    burn: int,
    seed: int,
) -> np.ndarray:
    """Exact Poisson branching network with uniform routing, recording first n_rec neurons.

    Uses exchangeability: total activity A_{t+1} ~ Poisson(N*h + m*A_t), and the
    count falling in the recorded subset of size n_rec is Binomial(A_t, f), distributed
    uniformly across the n_rec recorded neurons. Exact identical distribution to
    simulating all N neurons, in O(T + n_rec * mu * T) time!
    """
    np.random.seed(seed)
    h_tot = N * (1.0 - m) * mu
    f = n_rec / N
    a = int(round(N * mu))
    for _ in range(burn):
        lam = h_tot + m * a
        if lam < 0.0:
            lam = 0.0
        a = np.random.poisson(lam)
    X = np.zeros((T, n_rec), dtype=np.int16)
    for t in range(T):
        if a > 0:
            if n_rec == N:
                n_sub = a
            else:
                n_sub = np.random.binomial(a, f)
            for _ in range(n_sub):
                j = np.random.randint(0, n_rec)
                X[t, j] += 1
        lam = h_tot + m * a
        a = np.random.poisson(lam)
    return X


def sim_branching(
    N: int,
    n_rec: int,
    m: float,
    mu: float,
    T: int,
    burn: int | None = None,
    seed: int = 0,
) -> np.ndarray:
    """Simulate homogeneous Poisson branching network and return (T, n_rec) counts."""
    if burn is None:
        tau = -1.0 / np.log(max(m, 1e-6))
        burn = max(500, int(15 * tau))
    return _sim_branching_sub_numba(int(N), int(n_rec), float(m), float(mu), int(T), int(burn), int(seed))


@njit(cache=True)
def _sim_er_branching_numba(
    targets: np.ndarray,  # shape (N, K), int32
    N: int,
    K: int,
    n_rec: int,
    m: float,
    mu: float,
    T: int,
    burn: int,
    seed: int,
) -> np.ndarray:
    """Sparse directed Erdos-Renyi branching network (exact spectral radius = m).

    Each spike from neuron i activates Poisson(m/K) spikes on each of its K
    fixed postsynaptic targets (or equivalently, draws Poisson(m) offspring and
    routes each uniformly to targets[i, 0..K-1]).
    """
    np.random.seed(seed)
    h = (1.0 - m) * mu
    rec_idx_limit = n_rec
    lam_prev = np.full(N, mu, dtype=np.float64)
    lam_next = np.empty(N, dtype=np.float64)
    X = np.zeros((T, rec_idx_limit), dtype=np.int16)

    total = burn + T
    for step in range(total):
        for i in range(N):
            lam_next[i] = h
        for i in range(N):
            c = np.random.poisson(lam_prev[i])
            if step >= burn and i < rec_idx_limit and c > 0:
                X[step - burn, i] = c
            if c > 0:
                n_off = np.random.poisson(m * c)
                for _ in range(n_off):
                    tgt = targets[i, np.random.randint(0, K)]
                    lam_next[tgt] += 1.0
        # Swap without copy
        tmp = lam_prev
        lam_prev = lam_next
        lam_next = tmp
    return X


def sim_er_branching(
    N: int,
    K: int,
    n_rec: int,
    m: float,
    mu: float,
    T: int,
    burn: int | None = None,
    seed: int = 0,
) -> np.ndarray:
    """Simulate sparse directed ER branching network (exact Perron eigenvalue = m)."""
    rng = np.random.default_rng(seed + 100003)
    # Build random directed out-degree K graph (no self-loops)
    targets = np.empty((N, K), dtype=np.int32)
    for i in range(N):
        t = rng.choice(N - 1, size=K, replace=False)
        t[t >= i] += 1
        targets[i] = t
    if burn is None:
        tau = -1.0 / np.log(max(m, 1e-6))
        burn = max(500, int(15 * tau))
    return _sim_er_branching_numba(targets, int(N), int(K), int(n_rec), float(m), float(mu), int(T), int(burn), int(seed))


@njit(cache=True)
def _sim_priv_ou_numba(T: int, n_rec: int, rho: float, sig_col: float, sig_white: float, burn: int, seed: int) -> np.ndarray:
    """Uncoupled neurons with private AR(1)/OU colored input + white noise."""
    np.random.seed(seed)
    s_in = sig_col * np.sqrt(max(0.0, 1.0 - rho * rho))
    eta = np.zeros(n_rec, dtype=np.float64)
    for i in range(n_rec):
        eta[i] = np.random.normal(0.0, sig_col)
    for _ in range(burn):
        for i in range(n_rec):
            eta[i] = rho * eta[i] + s_in * np.random.normal(0.0, 1.0)
    X = np.empty((T, n_rec), dtype=np.float64)
    for t in range(T):
        for i in range(n_rec):
            eta[i] = rho * eta[i] + s_in * np.random.normal(0.0, 1.0)
            X[t, i] = eta[i] + sig_white * np.random.normal(0.0, 1.0)
    return X


def sim_priv_ou(T: int, n_rec: int, rho: float, sig_col: float = 1.0, sig_white: float = 0.0, burn: int | None = None, seed: int = 0) -> np.ndarray:
    if burn is None:
        tau = -1.0 / np.log(max(rho, 1e-6))
        burn = max(200, int(10 * tau))
    return _sim_priv_ou_numba(int(T), int(n_rec), float(rho), float(sig_col), float(sig_white), int(burn), int(seed))


@njit(cache=True)
def _sim_priv_cox_numba(T: int, n_rec: int, rho: float, mu: float, sig_lam: float, burn: int, seed: int) -> np.ndarray:
    """Uncoupled Cox (inhomogeneous Poisson) spiking neurons driven by private OU rate."""
    np.random.seed(seed)
    s_in = sig_lam * np.sqrt(max(0.0, 1.0 - rho * rho))
    eta = np.zeros(n_rec, dtype=np.float64)
    for i in range(n_rec):
        eta[i] = np.random.normal(0.0, sig_lam)
    for _ in range(burn):
        for i in range(n_rec):
            eta[i] = rho * eta[i] + s_in * np.random.normal(0.0, 1.0)
    X = np.zeros((T, n_rec), dtype=np.int16)
    for t in range(T):
        for i in range(n_rec):
            eta[i] = rho * eta[i] + s_in * np.random.normal(0.0, 1.0)
            lam = mu + eta[i]
            if lam > 0.0:
                X[t, i] = np.random.poisson(lam)
    return X


def sim_priv_cox(T: int, n_rec: int, rho: float, mu: float, sig_lam: float, burn: int | None = None, seed: int = 0) -> np.ndarray:
    """Uncoupled Poisson spiking driven by private AR(1)/OU colored rate (exact zero cross-cov)."""
    if burn is None:
        tau = -1.0 / np.log(max(rho, 1e-6))
        burn = max(200, int(10 * tau))
    return _sim_priv_cox_numba(int(T), int(n_rec), float(rho), float(mu), float(sig_lam), int(burn), int(seed))


@njit(cache=True)
def _sim_priv_selfbranch_numba(T: int, n_rec: int, m_in: float, mu: float, burn: int, seed: int) -> np.ndarray:
    """Uncoupled independent 1-neuron Poisson branching processes (exact ACF m_in^k, zero cross)."""
    np.random.seed(seed)
    h = (1.0 - m_in) * mu
    a = np.full(n_rec, int(round(mu)), dtype=np.int64)
    for _ in range(burn):
        for i in range(n_rec):
            a[i] = np.random.poisson(h + m_in * a[i])
    X = np.zeros((T, n_rec), dtype=np.int16)
    for t in range(T):
        for i in range(n_rec):
            c = np.random.poisson(h + m_in * a[i])
            a[i] = c
            X[t, i] = c
    return X


def sim_priv_selfbranch(T: int, n_rec: int, m_in: float, mu: float, burn: int | None = None, seed: int = 0) -> np.ndarray:
    if burn is None:
        tau = -1.0 / np.log(max(m_in, 1e-6))
        burn = max(200, int(15 * tau))
    return _sim_priv_selfbranch_numba(int(T), int(n_rec), float(m_in), float(mu), int(burn), int(seed))


@njit(cache=True)
def _sim_shared_cox_numba(T: int, n_rec: int, rho: float, mu: float, sig_com: float, burn: int, seed: int) -> np.ndarray:
    """Uncoupled Cox Poisson neurons driven by a SINGLE shared colored OU rate eta_com(t)."""
    np.random.seed(seed)
    s_in = sig_com * np.sqrt(max(0.0, 1.0 - rho * rho))
    eta = np.random.normal(0.0, sig_com)
    for _ in range(burn):
        eta = rho * eta + s_in * np.random.normal(0.0, 1.0)
    X = np.zeros((T, n_rec), dtype=np.int16)
    for t in range(T):
        eta = rho * eta + s_in * np.random.normal(0.0, 1.0)
        lam = mu + eta
        if lam > 0.0:
            for i in range(n_rec):
                X[t, i] = np.random.poisson(lam)
    return X


def sim_shared_cox(T: int, n_rec: int, rho: float, mu: float, sig_com: float, burn: int | None = None, seed: int = 0) -> np.ndarray:
    if burn is None:
        tau = -1.0 / np.log(max(rho, 1e-6))
        burn = max(200, int(15 * tau))
    return _sim_shared_cox_numba(int(T), int(n_rec), float(rho), float(mu), float(sig_com), int(burn), int(seed))


@njit(cache=True)
def _sim_branching_plus_shared_numba(
    N: int,
    n_rec: int,
    m: float,
    mu: float,
    rho_in: float,
    sig_com: float,
    T: int,
    burn: int,
    seed: int,
) -> np.ndarray:
    """Subcritical branching network driven by a SLOW shared colored OU external input."""
    np.random.seed(seed)
    h_base = (1.0 - m) * mu
    s_in = sig_com * np.sqrt(max(0.0, 1.0 - rho_in * rho_in))
    f = n_rec / N
    eta = np.random.normal(0.0, sig_com)
    a = int(round(N * mu))
    for _ in range(burn):
        eta = rho_in * eta + s_in * np.random.normal(0.0, 1.0)
        h_i = max(0.0, h_base + eta)
        a = np.random.poisson(N * h_i + m * a)
    X = np.zeros((T, n_rec), dtype=np.int16)
    for t in range(T):
        if a > 0:
            n_sub = a if n_rec == N else np.random.binomial(a, f)
            for _ in range(n_sub):
                j = np.random.randint(0, n_rec)
                X[t, j] += 1
        eta = rho_in * eta + s_in * np.random.normal(0.0, 1.0)
        h_i = max(0.0, h_base + eta)
        a = np.random.poisson(N * h_i + m * a)
    return X


def sim_branching_plus_shared(
    N: int,
    n_rec: int,
    m: float,
    mu: float,
    rho_in: float,
    sig_com: float,
    T: int,
    burn: int | None = None,
    seed: int = 0,
) -> np.ndarray:
    if burn is None:
        tau = max(-1.0 / np.log(max(m, 1e-6)), -1.0 / np.log(max(rho_in, 1e-6)))
        burn = max(500, int(15 * tau))
    return _sim_branching_plus_shared_numba(
        int(N), int(n_rec), float(m), float(mu), float(rho_in), float(sig_com), int(T), int(burn), int(seed)
    )


@njit(cache=True)
def _sim_ou_sym_vs_shared_numba(
    model_type: int,  # 0=coupled sym (Model A), 1=filtered shared (Model B), 2=priv colored (Model C)
    N: int,
    n_rec: int,
    gamma_0: float,
    g: float,
    sigma: float,
    dt_sub: float,
    T: int,
    subsample_steps: int,
    burn: int,
    seed: int,
) -> np.ndarray:
    """Exact Euler-Maruyama (fine dt_sub) for Theorem 1 & 2 OU models."""
    np.random.seed(seed)
    sqdt = np.sqrt(dt_sub)
    ge = gamma_0 - g
    f = n_rec / N
    # Matched noise variances from Theorems 1 & 2
    sig_c = sigma * np.sqrt((gamma_0 * gamma_0 - ge * ge) / N)
    sig_p = sigma * np.sqrt(f * (gamma_0 * gamma_0 - ge * ge))

    x = np.zeros(n_rec, dtype=np.float64)
    # For Model A, exact decomposition x_bar + x_perp!
    # x_bar: d(x_bar) = -ge x_bar dt + (sigma/sqrt(N)) dW_bar
    # x_perp_i: d(x_perp_i) = -gamma_0 x_perp_i dt + sigma (dW_i - (1/sqrt(N)) dW_bar)
    # where dW_bar = sqrt(f) dW_sub_bar + sqrt(1-f) dW_rest!
    x_bar = 0.0
    x_perp = np.zeros(n_rec, dtype=np.float64)
    eta_com = 0.0
    eta_priv = np.zeros(n_rec, dtype=np.float64)

    X = np.empty((T, n_rec), dtype=np.float64)
    inv_sqrt_N = 1.0 / np.sqrt(float(N))
    total_steps = burn + T * subsample_steps
    for s in range(total_steps):
        if model_type == 0:
            w_sum = 0.0
            dw = np.empty(n_rec, dtype=np.float64)
            for i in range(n_rec):
                z = np.random.normal(0.0, 1.0)
                dw[i] = z
                w_sum += z
            w_rest = np.random.normal(0.0, 1.0) * np.sqrt(float(N - n_rec)) if n_rec < N else 0.0
            dw_bar = (w_sum + w_rest) * inv_sqrt_N
            x_bar += -ge * x_bar * dt_sub + sigma * inv_sqrt_N * sqdt * dw_bar
            for i in range(n_rec):
                dwp = dw[i] - inv_sqrt_N * dw_bar
                x_perp[i] += -gamma_0 * x_perp[i] * dt_sub + sigma * sqdt * dwp
                x[i] = x_bar + x_perp[i]
        elif model_type == 1:
            eta_com += -ge * eta_com * dt_sub + sig_c * sqdt * np.random.normal(0.0, 1.0)
            for i in range(n_rec):
                x[i] += (-gamma_0 * x[i] + eta_com) * dt_sub + sigma * sqdt * np.random.normal(0.0, 1.0)
        else:
            for i in range(n_rec):
                eta_priv[i] += -ge * eta_priv[i] * dt_sub + sig_p * sqdt * np.random.normal(0.0, 1.0)
                x[i] += (-gamma_0 * x[i] + eta_priv[i]) * dt_sub + sigma * sqdt * np.random.normal(0.0, 1.0)
        if s >= burn and (s - burn) % subsample_steps == 0:
            t = (s - burn) // subsample_steps
            if t < T:
                for i in range(n_rec):
                    X[t, i] = x[i]
    return X


def sim_ou_equiv(
    model: str,
    N: int,
    n_rec: int,
    gamma_0: float,
    g: float,
    sigma: float,
    dt: float,
    T: int,
    sub: int = 10,
    seed: int = 0,
) -> np.ndarray:
    """Simulate continuous-time Model A ('coupled'), B ('shared'), or C ('private')."""
    mt = {"coupled": 0, "shared": 1, "private": 2}[model]
    dt_sub = dt / sub
    tau_e = 1.0 / (gamma_0 - g)
    burn = max(200, int(10 * tau_e / dt_sub))
    return _sim_ou_sym_vs_shared_numba(mt, int(N), int(n_rec), float(gamma_0), float(g), float(sigma), float(dt_sub), int(T), int(sub), int(burn), int(seed))
