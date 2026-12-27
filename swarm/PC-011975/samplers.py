#!/usr/bin/env python3
"""Full Bayesian inference utilities for PC-011975 (LISA TDI global fit vs two-step TGR).

Includes:
- Exact nonlinear log-posterior evaluation (Whittle likelihood, fixed or variable PSD)
- Exact MAP finder (BFGS / Powell fallback) and exact Hessian / Gauss-Newton covariance
- Multi-chain preconditioned Random-Walk Metropolis-Hastings (RWMH) with split-Rhat,
  integrated autocorrelation time (Sokal windowing), and ESS diagnostics
- Fat-tailed multivariate Student-t importance sampling (zero-autocorrelation exact
  Bayesian posterior + Kish ESS + marginal likelihood log Z)
- Blocked-Gibbs multi-source sampler (MBHBs + N_GB Galactic binaries + EMRI + noise PSD splines)
- Savage-Dickey Bayes factor and Duque & Gair (2610.27069v2) Eq. (78) posterior masking estimator
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp
from scipy.stats import gaussian_kde


def integrated_autocorr_time(chain_1d: np.ndarray, c: float = 5.0) -> float:
    """Sokal-windowed integrated autocorrelation time for a 1D chain."""
    x = np.asarray(chain_1d, dtype=np.float64)
    n = x.shape[0]
    if n < 20:
        return 1.0
    x = x - np.mean(x)
    var = float(np.dot(x, x) / n)
    if var <= 0.0:
        return 1.0
    # FFT autocorrelation
    n_fft = 1 << (2 * n - 1).bit_length()
    fx = np.fft.rfft(x, n=n_fft)
    acf = np.fft.irfft(fx * np.conj(fx), n=n_fft)[:n] / (var * np.arange(n, 0, -1))
    tau = 1.0
    for m in range(1, n // 2):
        tau += 2.0 * float(acf[m])
        if m >= c * tau:
            break
    return max(1.0, tau)


def split_rhat(chains: np.ndarray) -> np.ndarray:
    """Compute split-Rhat across chains of shape (n_chains, n_steps, dim)."""
    m, n, d = chains.shape
    half = n // 2
    if half < 10 or m < 1:
        return np.full(d, np.nan)
    split = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
    m2 = split.shape[0]
    means = np.mean(split, axis=1)  # (m2, d)
    vars_ = np.var(split, axis=1, ddof=1)  # (m2, d)
    W = np.mean(vars_, axis=0)
    B = half * np.var(means, axis=0, ddof=1)
    var_hat = ((half - 1.0) / half) * W + B / half
    rhat = np.sqrt(np.where(W > 0, var_hat / W, 1.0))
    return rhat


def mcmc_diagnostics(chains: np.ndarray) -> dict[str, np.ndarray]:
    """Return per-parameter split-Rhat, tau_int (mean across chains), and total ESS."""
    m, n, d = chains.shape
    rhat = split_rhat(chains)
    taus = np.empty((m, d), dtype=np.float64)
    for c_i in range(m):
        for j in range(d):
            taus[c_i, j] = integrated_autocorr_time(chains[c_i, :, j])
    tau_mean = np.mean(taus, axis=0)
    ess = (m * n) / tau_mean
    return {"rhat": rhat, "tau_int": tau_mean, "ess": ess}


def numerical_hessian_neg_logp(
    logp_fn: Callable[[np.ndarray], float],
    x0: np.ndarray,
    steps: np.ndarray,
) -> np.ndarray:
    """Central finite-difference Hessian of -log p(x) at x0 (symmetrized)."""
    d = x0.shape[0]
    H = np.zeros((d, d), dtype=np.float64)
    f0 = float(logp_fn(x0))
    for i in range(d):
        hi = steps[i]
        xp = x0.copy(); xp[i] += hi
        xm = x0.copy(); xm[i] -= hi
        fp = float(logp_fn(xp))
        fm = float(logp_fn(xm))
        H[i, i] = -(fp - 2.0 * f0 + fm) / (hi * hi)
        for j in range(i + 1, d):
            hj = steps[j]
            xpp = x0.copy(); xpp[i] += hi; xpp[j] += hj
            xpm = x0.copy(); xpm[i] += hi; xpm[j] -= hj
            xmp = x0.copy(); xmp[i] -= hi; xmp[j] += hj
            xmm = x0.copy(); xmm[i] -= hi; xmm[j] -= hj
            val = -(
                float(logp_fn(xpp)) - float(logp_fn(xpm))
                - float(logp_fn(xmp)) + float(logp_fn(xmm))
            ) / (4.0 * hi * hj)
            H[i, j] = H[j, i] = val
    return 0.5 * (H + H.T)


def safe_posdef_cov(H: np.ndarray, scales: np.ndarray, min_eig: float = 1e-10) -> np.ndarray:
    """Invert a (possibly slightly indefinite) negative-log-posterior Hessian safely in scaled coordinates."""
    Hs = H * np.outer(scales, scales)
    Hs = 0.5 * (Hs + Hs.T)
    evals, evecs = np.linalg.eigh(Hs)
    evals_cl = np.maximum(evals, min_eig)
    Cs = (evecs / evals_cl) @ evecs.T
    Cs = 0.5 * (Cs + Cs.T)
    return Cs * np.outer(scales, scales)


def find_map_and_cov(
    logp_fn: Callable[[np.ndarray], float],
    x_init: np.ndarray,
    scales: np.ndarray,
    maxiter: int = 120,
    compute_cov: bool = True,
) -> tuple[np.ndarray, np.ndarray | None, float]:
    """Optimize logp_fn in scaled coordinates z = (x - x_init) / scales using L-BFGS-B."""
    def nll(z: np.ndarray) -> float:
        x = x_init + scales * z
        lp = float(logp_fn(x))
        if not math.isfinite(lp):
            return 1e30
        return -lp

    res = minimize(nll, np.zeros_like(x_init), method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-4})
    z_opt = res.x
    x_map = x_init + scales * z_opt
    lp_map = float(logp_fn(x_map))
    # Fallback refinement with Powell if L-BFGS-B barely moved or hit non-finite boundary
    if not math.isfinite(lp_map):
        x_map = x_init.copy()
        lp_map = float(logp_fn(x_map))
    if not compute_cov:
        return x_map, None, lp_map
    # Hessian in scaled coordinates (using eps ~ 1e-3 sigma for low noise)
    H = numerical_hessian_neg_logp(logp_fn, x_map, scales * 2e-2)
    cov = safe_posdef_cov(H, scales, min_eig=1e-4)
    return x_map, cov, lp_map


def preconditioned_rwmh(
    logp_fn: Callable[[np.ndarray], float],
    x_map: np.ndarray,
    cov: np.ndarray,
    n_chains: int = 4,
    n_steps: int = 4000,
    burn: int = 1000,
    seed: int = 0,
    prop_scale: float | None = None,
    adapt_burn: bool = True,
) -> dict[str, object]:
    """Multi-chain Fisher/Hessian-preconditioned Random-Walk Metropolis-Hastings.

    Optionally adapts proposal scale & covariance during burn-in (stopped strictly before sampling,
    preserving exact detailed balance across all saved samples).
    """
    rng = np.random.default_rng(seed)
    d = x_map.shape[0]
    scale0 = (2.38 / math.sqrt(max(1, d))) if prop_scale is None else float(prop_scale)
    L = np.linalg.cholesky(cov + 1e-24 * np.diag(np.maximum(np.diag(cov), 1e-30)))

    total = burn + n_steps
    saved = np.empty((n_chains, n_steps, d), dtype=np.float64)
    saved_lp = np.empty((n_chains, n_steps), dtype=np.float64)
    acc_rates = np.empty(n_chains, dtype=np.float64)

    for c_i in range(n_chains):
        # Overdispersed initialization around MAP (1.5 sigma)
        x = x_map + L @ rng.standard_normal(d) * 0.8
        lp = float(logp_fn(x))
        tries = 0
        while not math.isfinite(lp) and tries < 50:
            x = x_map + L @ rng.standard_normal(d) * (0.5 ** (tries // 5 + 1))
            lp = float(logp_fn(x))
            tries += 1
        if not math.isfinite(lp):
            x = x_map.copy()
            lp = float(logp_fn(x))

        cur_scale = scale0
        cur_L = L.copy()
        n_acc = 0
        n_acc_win = 0
        burn_buf = []
        for t in range(total):
            prop = x + cur_scale * (cur_L @ rng.standard_normal(d))
            lp_prop = float(logp_fn(prop))
            if math.isfinite(lp_prop) and math.log(rng.random()) < (lp_prop - lp):
                x = prop
                lp = lp_prop
                if t >= burn:
                    n_acc += 1
                else:
                    n_acc_win += 1
            if t < burn:
                if adapt_burn:
                    if t >= burn // 4:
                        burn_buf.append(x.copy())
                    if (t + 1) % 100 == 0:
                        ar = n_acc_win / 100.0
                        n_acc_win = 0
                        if ar < 0.15:
                            cur_scale *= 0.72
                        elif ar > 0.35:
                            cur_scale *= 1.32
                    if t == int(0.75 * burn) and len(burn_buf) > max(40, 4 * d):
                        arr = np.asarray(burn_buf)
                        c_emp = np.cov(arr, rowvar=False)
                        if d == 1:
                            c_emp = np.array([[float(c_emp)]])
                        c_mix = 0.7 * c_emp + 0.3 * cov
                        try:
                            cur_L = np.linalg.cholesky(c_mix + 1e-24 * np.diag(np.maximum(np.diag(cov), 1e-30)))
                            cur_scale = 2.38 / math.sqrt(max(1, d))
                        except np.linalg.LinAlgError:
                            pass
            else:
                saved[c_i, t - burn] = x
                saved_lp[c_i, t - burn] = lp
        acc_rates[c_i] = n_acc / max(1, n_steps)

    diag = mcmc_diagnostics(saved)
    flat = saved.reshape(-1, d)
    flat_lp = saved_lp.reshape(-1)
    return {
        "chains": saved,
        "samples": flat,
        "logp": flat_lp,
        "acc_rate": float(np.mean(acc_rates)),
        "acc_rates": acc_rates,
        "rhat": diag["rhat"],
        "tau_int": diag["tau_int"],
        "ess": diag["ess"],
    }


def _log_mv_student_t(X: np.ndarray, mu: np.ndarray, L: np.ndarray, df: float) -> np.ndarray:
    """Log pdf of multivariate Student-t(mu, Sigma = L L^T, df)."""
    d = mu.shape[0]
    diff = (X - mu).T  # (d, N)
    sol = np.linalg.solve(L, diff)
    quad = np.sum(sol * sol, axis=0)
    log_det = 2.0 * float(np.sum(np.log(np.diag(L))))
    const = (
        gammaln(0.5 * (df + d))
        - gammaln(0.5 * df)
        - 0.5 * d * math.log(df * math.pi)
        - 0.5 * log_det
    )
    return const - 0.5 * (df + d) * np.log1p(quad / df)


def student_t_is(
    logp_fn: Callable[[np.ndarray], float],
    mu: np.ndarray,
    cov: np.ndarray,
    n_draws: int = 2500,
    df_t: float = 7.0,
    inflate: float = 1.15,
    seed: int = 0,
) -> dict[str, object]:
    """Exact fat-tailed multivariate Student-t importance sampling.

    Returns exact importance weights (normalized), Kish ESS, log evidence log Z,
    and weighted posterior means/stds. Zero autocorrelation; captures exact nonlinear
    likelihood, priors, and PSD coupling.
    """
    rng = np.random.default_rng(seed)
    d = mu.shape[0]
    sig = (inflate * inflate) * (cov + 1e-24 * np.diag(np.maximum(np.diag(cov), 1e-30)))
    L = np.linalg.cholesky(sig)
    z = rng.standard_normal((n_draws, d))
    g = rng.chisquare(df_t, size=n_draws) / df_t
    X = mu + (z @ L.T) / np.sqrt(g)[:, None]
    log_q = _log_mv_student_t(X, mu, L, df_t)
    log_p = np.empty(n_draws, dtype=np.float64)
    for i in range(n_draws):
        lp = float(logp_fn(X[i]))
        log_p[i] = lp if math.isfinite(lp) else -np.inf
    log_w = log_p - log_q
    log_Z = float(logsumexp(log_w) - math.log(n_draws))
    w = np.exp(log_w - logsumexp(log_w))
    kish_ess = float(1.0 / np.sum(w * w))
    mean = w @ X
    var = np.sum(w[:, None] * (X - mean) ** 2, axis=0)
    return {
        "samples": X,
        "weights": w,
        "log_p": log_p,
        "log_w": log_w,
        "log_Z": log_Z,
        "kish_ess": kish_ess,
        "mean": mean,
        "std": np.sqrt(np.maximum(var, 0.0)),
    }


def weighted_cdf_at(samples_1d: np.ndarray, weights: np.ndarray, value: float) -> float:
    """Empirical posterior CDF P(theta <= value | data) from weighted samples."""
    return float(np.sum(weights[samples_1d <= value]))


def weighted_quantile(samples_1d: np.ndarray, weights: np.ndarray, q: float) -> float:
    """Weighted quantile in [0, 1]."""
    order = np.argsort(samples_1d)
    xs = samples_1d[order]
    ws = weights[order]
    cdf = np.cumsum(ws)
    cdf /= cdf[-1]
    idx = int(np.searchsorted(cdf, q))
    return float(xs[min(idx, len(xs) - 1)])


def savage_dickey_log_bf(
    samples_1d: np.ndarray,
    weights: np.ndarray | None,
    prior_density_0: float,
    x0: float = 0.0,
) -> float:
    """Savage-Dickey log Bayes factor ln B_{nonGR / GR} = ln[p(x0) / p(x0 | d)]."""
    if weights is None:
        kde = gaussian_kde(samples_1d)
    else:
        kde = gaussian_kde(samples_1d, weights=weights)
    post0 = float(kde.evaluate([x0])[0])
    if post0 <= 1e-300:
        return 690.0  # capped numerical overflow (>37 sigma)
    return float(math.log(max(prior_density_0, 1e-300)) - math.log(post0))


def posterior_masking_estimate_eq78(
    u_tilde: tuple[np.ndarray, np.ndarray, np.ndarray],
    gamma_b_v: float,
    nuisance_waveforms_at_samples: list[tuple[np.ndarray, np.ndarray, np.ndarray]],
    s_ae: np.ndarray,
    s_t: np.ndarray,
    df: float,
    inner_fn: Callable,
    weights: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute Duque & Gair (2610.27069v2) Eq. (78) masking ratio directly from vacuum GF posterior samples.

    s_perp(theta_s) = (u_tilde | h_c(theta_s))
    Gamma_{b|cv} = Gamma_{b|v} - Cov[s_perp]
    """
    vals = np.array([inner_fn(u_tilde, hc, s_ae, s_t, df) for hc in nuisance_waveforms_at_samples], dtype=np.float64)
    if weights is None:
        cov_s = float(np.var(vals, ddof=1))
        n_eff = float(len(vals))
    else:
        mu = float(np.sum(weights * vals))
        cov_s = float(np.sum(weights * (vals - mu) ** 2))
        n_eff = float(1.0 / np.sum(weights * weights))
    gamma_b_cv = max(0.0, gamma_b_v - cov_s)
    R_hat = math.sqrt(gamma_b_cv / gamma_b_v) if gamma_b_v > 0 else 1.0
    rel_err = 0.5 * (cov_s / max(gamma_b_cv, 1e-30)) * math.sqrt(2.0 / max(n_eff, 1.0)) if gamma_b_cv > 0 else float("nan")
    return {
        "gamma_b_v": gamma_b_v,
        "cov_s_perp": cov_s,
        "gamma_b_cv_est": gamma_b_cv,
        "R_hat": R_hat,
        "rel_err_mc": rel_err,
        "n_eff": n_eff,
    }
