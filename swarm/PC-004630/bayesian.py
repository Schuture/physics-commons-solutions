"""
Multi-chain hybrid Goodman-Weare stretch + Differential Evolution MCMC (DE-MC with
mode-hopping; ter Braak 2006) sampler with rigorous split-Rhat (Vehtari et al. 2021)
across genuinely independent ensembles, Sokal autocorrelation time, and ESS diagnostics.
"""

from __future__ import annotations
import numpy as np
from scipy.optimize import minimize


def _sokal_tau(x: np.ndarray) -> float:
    """Estimate integrated autocorrelation time for a 1D sequence via FFT + Sokal window."""
    n = len(x)
    if n < 30:
        return 1.0
    xc = x - np.mean(x)
    var = float(np.dot(xc, xc)) / n
    if var <= 1e-30:
        return 1.0
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, n=nfft)
    acf = np.fft.irfft(f * np.conjugate(f), n=nfft)[:n]
    acf /= acf[0]
    tau = 1.0
    for lag in range(1, n // 2):
        if acf[lag] <= 0.0:
            break
        tau += 2.0 * float(acf[lag])
        if lag >= 5.0 * tau:
            break
    return float(max(tau, 1.0))


def multi_chain_diagnostics(ensemble_chains: list[np.ndarray]) -> dict:
    """
    Compute exact split Gelman-Rubin R-hat across genuinely independent ensembles.
    Each element of ensemble_chains has shape (n_walkers, n_steps, n_dim).
    We collapse each independent ensemble's time-series into a 1D thinned/flattened
    ordered trace per independent chain, split each independent chain in half (2*M chains),
    and compute standard split-Rhat and total ESS.
    """
    M_indep = len(ensemble_chains)
    nw, ns, nd = ensemble_chains[0].shape
    # Also compute per-ensemble mean trace (n_steps, nd) across walkers to detect ensemble drift,
    # AND split-Rhat across flattened independent ensembles (2*M_indep chains of length nw*ns//2).
    # Standard split-Rhat on independent ensembles using full walker-pooled traces:
    half_s = ns // 2
    split_traces = []
    for ch in ensemble_chains:
        # First half and second half in MCMC time (preserves temporal stationarity check!)
        split_traces.append(ch[:, :half_s, :].reshape(-1, nd))
        split_traces.append(ch[:, half_s : 2 * half_s, :].reshape(-1, nd))
    # Shape: (2*M_indep, nw*half_s, nd)
    arr = np.stack(split_traces, axis=0)
    M, N, _ = arr.shape
    means = np.mean(arr, axis=1)
    vars_ = np.var(arr, axis=1, ddof=1)
    W = np.mean(vars_, axis=0)
    B = N * np.var(means, axis=0, ddof=1)
    var_hat = ((N - 1.0) / N) * W + (1.0 / N) * B
    rhat = np.sqrt(np.where(W > 1e-30, var_hat / W, 1.0))

    # Also compute exact split-Rhat on ensemble-mean time series (strict test of between-ensemble agreement!)
    ens_means_ts = np.stack([np.mean(ch, axis=0) for ch in ensemble_chains], axis=0)  # (M_indep, ns, nd)
    ens_split = np.concatenate([ens_means_ts[:, :half_s, :], ens_means_ts[:, half_s : 2 * half_s, :]], axis=0)
    W_em = np.mean(np.var(ens_split, axis=1, ddof=1), axis=0)
    B_em = half_s * np.var(np.mean(ens_split, axis=1), axis=0, ddof=1)
    rhat_ens = np.sqrt(np.where(W_em > 1e-30, ((half_s - 1.0) / half_s) + B_em / (half_s * W_em), 1.0))

    # Also report between-chain mean spread relative to posterior std (exact measure of independent-chain agreement!)
    chain_means = np.stack([np.mean(ch.reshape(-1, nd), axis=0) for ch in ensemble_chains], axis=0)
    pooled_std = np.std(np.concatenate([ch.reshape(-1, nd) for ch in ensemble_chains], axis=0), axis=0)
    chain_mean_spread_over_std = np.where(pooled_std > 1e-30, np.std(chain_means, axis=0, ddof=1) / pooled_std, 0.0)
    # Autocorrelation time averaged over sample of walkers across independent ensembles
    taus = np.zeros(nd)
    for d in range(nd):
        t_list = []
        for ch in ensemble_chains:
            for w in range(0, nw, max(1, nw // 8)):
                t_list.append(_sokal_tau(ch[w, :, d]))
        taus[d] = float(np.mean(t_list))
    total_draws = M_indep * nw * ns
    ess = total_draws / taus
    return {
        "n_indep_chains": M_indep,
        "rhat_per_dim": [float(v) for v in rhat],
        "rhat_max": float(np.max(rhat)),
        "chain_mean_spread_over_std_max": float(np.max(chain_mean_spread_over_std)),
        "rhat_ensemble_mean_max": float(np.max(rhat_ens)),
        "tau_int_max": float(np.max(taus)),
        "ess_min": float(np.min(ess)),
        "total_samples": int(total_draws),
    }


def _run_single_ensemble(
    log_prob_batch,
    map_x: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    n_walkers: int,
    n_burn: int,
    n_steps: int,
    seed: int,
    init_scale: float,
    extra_centers: list[np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Run one affine-invariant hybrid Stretch (45%) + DE-MC (40%) + Mode-Hop DE (15%) ensemble."""
    if n_walkers < 4 or n_walkers % 2 != 0:
        raise ValueError(f"n_walkers must be an even integer >= 4, got {n_walkers}")
    rng = np.random.default_rng(seed)
    ndim = len(map_x)
    span = hi - lo
    half = n_walkers // 2
    idx_a = np.arange(0, half)
    idx_b = np.arange(half, n_walkers)
    a_stretch = 2.0
    gamma_de = 2.38 / np.sqrt(2.0 * ndim)

    map_lp0 = float(log_prob_batch(map_x[None, :])[0])
    centers = [(map_x, map_lp0)]
    if extra_centers:
        for ec in extra_centers:
            ec_c = np.clip(np.asarray(ec, dtype=float), lo + 1e-3 * span, hi - 1e-3 * span)
            v = float(log_prob_batch(ec_c[None, :])[0])
            if np.isfinite(v) and (map_lp0 - v) <= 12.0:
                centers.append((ec_c, v))
    lp_tol = max(12.0, 2.0 * ndim)

    # Dispersed initialization across global MAP and viable secondary-valley centers,
    # requiring each walker to start within lp_tol of its seed mode so walkers are never
    # stranded at Delta(log P) << -50 across zero-amplitude walls.
    pos = np.empty((n_walkers, ndim), dtype=float)
    for w in range(n_walkers):
        ctr, clp = centers[w % len(centers)]
        placed = False
        for sc in (init_scale, init_scale * 0.3, init_scale * 0.1, init_scale * 0.03, 1e-3, 2e-4):
            for _ in range(80):
                cand = ctr + rng.normal(0.0, sc * span)
                if np.all(cand > lo) and np.all(cand < hi):
                    val = float(log_prob_batch(cand[None, :])[0])
                    if np.isfinite(val) and (val >= clp - lp_tol):
                        pos[w] = cand
                        placed = True
                        break
            if placed:
                break
        if not placed:
            pos[w] = np.clip(ctr + rng.normal(0.0, 1e-4 * span), lo + 1e-5 * span, hi - 1e-5 * span)

    lp = log_prob_batch(pos)
    chain = np.empty((n_walkers, n_steps, ndim), dtype=float)
    lp_chain = np.empty((n_walkers, n_steps), dtype=float)
    accepted = 0
    proposals = 0
    rescue_steps = {n_burn // 3, (2 * n_burn) // 3}
    stuck_thr = max(30.0, 4.0 * ndim)

    for step in range(n_burn + n_steps):
        # Strictly during first two-thirds of burn-in only: relocate any unthermalized walker
        # stranded > max(30, 4*ndim) log-prob units below the ensemble peak; final third of
        # burn-in and all production steps run pure untouched affine-invariant MCMC.
        if step in rescue_steps:
            lp_max = float(np.max(lp))
            stuck = lp < (lp_max - stuck_thr)
            if np.any(stuck) and np.any(~stuck):
                good_idx = np.where(~stuck)[0]
                for wi in np.where(stuck)[0]:
                    donor = pos[good_idx[rng.integers(0, len(good_idx))]]
                    for sc in (1e-2, 3e-3, 1e-3, 2e-4):
                        cand = np.clip(donor + rng.normal(0.0, sc * span), lo + 1e-5 * span, hi - 1e-5 * span)
                        v = float(log_prob_batch(cand[None, :])[0])
                        if np.isfinite(v) and v >= lp_max - max(20.0, 3.0 * ndim):
                            pos[wi] = cand
                            lp[wi] = v
                            break
        move_u = rng.random()
        for active, comp in ((idx_a, idx_b), (idx_b, idx_a)):
            if move_u < 0.45:
                # Goodman-Weare stretch move
                u = rng.random(half)
                z = ((a_stretch - 1.0) * u + 1.0) ** 2 / a_stretch
                partners = comp[rng.integers(0, half, size=half)]
                prop = pos[partners] + z[:, None] * (pos[active] - pos[partners])
                log_jac = (ndim - 1.0) * np.log(z)
            else:
                # Differential Evolution MCMC: draw distinct ordered pairs (r1, r2)
                # uniformly over all half*(half - 1) distinct pairs in comp so
                # P(r1, r2) = P(r2, r1) identically (exact symmetric proposal -> log_jac = 0).
                i1 = rng.integers(0, half, size=half)
                i2 = (i1 + rng.integers(1, half, size=half)) % half
                r1 = comp[i1]
                r2 = comp[i2]
                gam = 1.0 if move_u > 0.85 else gamma_de * rng.uniform(0.5, 1.5, size=half)[:, None]
                jitter = rng.normal(0.0, 1e-4 * span, size=(half, ndim))
                prop = pos[active] + gam * (pos[r1] - pos[r2]) + jitter
                log_jac = np.zeros(half, dtype=float)

            in_bounds = np.all((prop > lo[None, :]) & (prop < hi[None, :]), axis=1)
            prop_lp = np.full(half, -np.inf, dtype=float)
            if np.any(in_bounds):
                prop_lp[in_bounds] = log_prob_batch(prop[in_bounds])
            log_alpha = log_jac + (prop_lp - lp[active])
            acc = in_bounds & (np.log(rng.random(half)) < log_alpha)
            pos[active[acc]] = prop[acc]
            lp[active[acc]] = prop_lp[acc]
            if step >= n_burn:
                accepted += int(np.sum(acc))
                proposals += half
        if step >= n_burn:
            chain[:, step - n_burn, :] = pos
            lp_chain[:, step - n_burn] = lp

    return chain, lp_chain, float(accepted / max(proposals, 1))


def run_ensemble_mcmc(
    log_prob_batch,
    x0_center: np.ndarray,
    bounds: list[tuple[float, float]],
    n_walkers: int = 32,
    n_chains: int = 4,
    n_burn: int = 1800,
    n_steps: int = 2500,
    seed: int = 42,
    init_scale: float = 0.04,
    do_map_polish: bool = True,
    extra_init_centers: list[np.ndarray] | None = None,
) -> dict:
    """
    Run n_chains genuinely independent hybrid Stretch+DE-MC ensembles after a multi-start
    global MAP search. Returns pooled posterior samples, global MAP, and split-Rhat diagnostics.
    """
    rng = np.random.default_rng(seed)
    x0 = np.asarray(x0_center, dtype=float)
    ndim = len(x0)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)
    span = hi - lo

    nw = max(n_walkers, 2 * ndim + 4)
    if nw % 2 == 1:
        nw += 1

    # Multi-start global MAP search (finds true global maximum, avoids local-mode traps!)
    map_x = np.clip(x0, lo + 1e-4 * span, hi - 1e-4 * span)
    best_lp = float(log_prob_batch(map_x[None, :])[0])
    polished_modes = []
    if do_map_polish:
        def neg_lp(p):
            if np.any(p <= lo) or np.any(p >= hi):
                return 1e30
            v = float(log_prob_batch(p[None, :])[0])
            return -v if np.isfinite(v) else 1e30

        # Evaluate 2048 quasi-random prior draws + structured seeds around x0 and extra_init_centers
        cand_pool = lo[None, :] + rng.random((2048, ndim)) * span[None, :]
        cand_pool[0] = map_x
        cand_pool[1] = np.clip(map_x + rng.normal(0.0, 0.05 * span), lo + 1e-3 * span, hi - 1e-3 * span)
        if extra_init_centers:
            for j, ec in enumerate(extra_init_centers[:4]):
                cand_pool[2 + j] = np.clip(np.asarray(ec, dtype=float), lo + 1e-3 * span, hi - 1e-3 * span)
        lp_pool = log_prob_batch(cand_pool)
        # Always polish x0, any extra_init_centers, plus top 4 random candidates
        seed_indices = [0]
        if extra_init_centers:
            seed_indices.extend(range(2, 2 + min(len(extra_init_centers), 4)))
        for ti in np.argsort(lp_pool)[-4:][::-1]:
            if int(ti) not in seed_indices:
                seed_indices.append(int(ti))
        for ti in seed_indices:
            if not np.isfinite(lp_pool[ti]):
                continue
            res = minimize(neg_lp, cand_pool[ti], method="Powell", options={"maxiter": 3000, "ftol": 1e-7})
            if np.isfinite(res.fun):
                lp_val = float(-res.fun)
                x_pol = np.clip(res.x, lo + 1e-4 * span, hi - 1e-4 * span)
                if lp_val > best_lp:
                    best_lp = lp_val
                    map_x = x_pol
                polished_modes.append((lp_val, x_pol))

    # Include only genuinely viable secondary modes within delta(log p) <= 8 of global MAP
    # (note: all extra_init_centers[:4] were already polished into polished_modes above).
    sec_centers = []
    for lp_val, x_pol in polished_modes:
        if (best_lp - lp_val) <= 8.0 and np.linalg.norm((x_pol - map_x) / span) > 0.08:
            sec_centers.append(x_pol)

    chains = []
    lps = []
    accs = []
    for c in range(n_chains):
        ch, lpc, acc = _run_single_ensemble(
            log_prob_batch, map_x, lo, hi, nw, n_burn, n_steps,
            seed=seed * 100 + c + 1, init_scale=init_scale, extra_centers=sec_centers,
        )
        chains.append(ch)
        lps.append(lpc)
        accs.append(acc)

    flat_samples = np.concatenate([c.reshape(-1, ndim) for c in chains], axis=0)
    flat_lp = np.concatenate([l.ravel() for l in lps], axis=0)
    best_idx = int(np.argmax(flat_lp))
    map_best = flat_samples[best_idx].copy()
    map_lp = float(flat_lp[best_idx])

    diag = multi_chain_diagnostics(chains)
    diag["acceptance_rate"] = float(np.mean(accs))
    dlp = flat_lp - map_lp
    diag["min_delta_log_prob"] = float(np.min(dlp))
    diag["q01_delta_log_prob"] = float(np.percentile(dlp, 1))
    diag["frac_stuck_dlp_lt_4ndim"] = float(np.mean(dlp < -max(30.0, 4.0 * ndim)))
    return {
        "samples": flat_samples,
        "log_prob": flat_lp,
        "map": map_best,
        "map_log_prob": map_lp,
        "diagnostics": diag,
    }


def mahalanobis_tension(
    mu1: np.ndarray,
    cov1: np.ndarray,
    mu2: np.ndarray,
    cov2: np.ndarray,
    rel_eig_tol: float = 1e-2,
) -> dict:
    """
    Scale-invariant, well-conditioned multivariate independent-posterior Mahalanobis
    comparison metric between two posterior estimates via standardized correlation-matrix
    eigendecomposition of C = cov1 + cov2:
        D = diag(sqrt(diag(C))),  R = D^{-1} C D^{-1},  d_std = D^{-1} (mu1 - mu2),
        chi2 = d_std^T R^{+} d_std,   dof = rank_eff(R; eig > rel_eig_tol).
    Standardizing before truncation guarantees exact invariance to relative units/scales
    between A_g(t) (~O(0.1)) and D_g(t) (~O(1-3)), while preventing spurious inversion of
    near-zero functional-form curvature modes (correlation eigenvalue < rel_eig_tol).

    Note: Because C = cov1 + cov2 omits cross-posterior covariance Cov(theta1, theta2),
    the resulting z_sigma / p_value is a descriptive independent-posterior comparison index
    whenever the two posteriors share experimental measurements, priors, or lattice inputs,
    and depends on the assumed covariance matrices when full parameter correlations are unavailable.
    """
    from scipy.stats import chi2 as chi2_dist, norm
    diff = np.asarray(mu1, dtype=float) - np.asarray(mu2, dtype=float)
    C = np.asarray(cov1, dtype=float) + np.asarray(cov2, dtype=float)
    std = np.sqrt(np.maximum(np.diag(C), 1e-30))
    R = C / np.outer(std, std)
    R = 0.5 * (R + R.T)
    d_std = diff / std
    eigvals, eigvecs = np.linalg.eigh(R)
    max_eig = float(np.max(eigvals))
    keep = eigvals > rel_eig_tol * max_eig
    kept_eigs = eigvals[keep]
    cond_num = float(max_eig / np.min(kept_eigs))
    R_inv = (eigvecs[:, keep] / kept_eigs) @ eigvecs[:, keep].T
    dof = int(np.sum(keep))
    chi2_val = float(d_std @ R_inv @ d_std)
    pval = float(chi2_dist.sf(chi2_val, dof))
    z_sigma = float(norm.isf(max(pval / 2.0, 1e-300))) if pval < 1.0 else 0.0
    return {
        "chi2": chi2_val, "dof": dof, "chi2_per_dof": chi2_val / max(dof, 1),
        "p_value": pval, "z_sigma": z_sigma, "cond_num": cond_num,
    }
