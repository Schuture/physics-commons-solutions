#!/usr/bin/env python3
"""
Step 2: Model-Independent Bayesian Inclination Deprojection & Audit of Kamann+2025 Eq. (1)-(2)
for NGC 1866 (~200 Myr) and NGC 1856 (~320 Myr).

All quadrature kernels and Goodman-Weare affine-invariant ensemble MCMC samplers are
Numba-JIT compiled for exact, reproducible, fast execution (~20-40 s total on <=2 cores).

Computes:
  1. Analytic + mock-injection + real-data audit of Kamann+2025 Eq. (1)-(2) variance bug
     (sigma_V^2 + eps^2 vs exact sigma_V^2 * sin^2(i) + eps^2 with V_eq >= 0 truncation).
  2. Exact quadrature-converged hierarchical Bayesian deprojection across:
     - Full MS (19 < F438W < 20, -0.2 < Delta_UB < 1.2) decoupled from colour models
     - Mass/magnitude bins ([18,19), [19,20), [20,21), [21,22)) with Be-star right-censoring check
     - Colour slices (bMS, intermediate, rMS-core, rMS-red)
     - Cluster radius bins (inner vs outer & terciles)
     comparing M1 (1-Gauss), M2 (Unimodal Beta), M3 (2-Gauss Mixture), and M4 (Penalized Log-Spline)
     via BIC, WAIC, importance-sampled Bayes factors, and posterior-predictive KS tests.
  3. Explicit convergence tables (N_u = 16..256, N_V = 100..400, MCMC steps, V_floor, quality cuts)
     and mock-injection recovery tests.
"""

import os
import json
import math
import time
import numpy as np
import pandas as pd
from numba import njit
from scipy.optimize import minimize
from scipy.special import betaln, logsumexp, gammaln
from scipy.stats import kstest

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# Fast Numba exact quadrature & MCMC kernels
# ---------------------------------------------------------------------------
@njit
def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x * 0.7071067811865475))


@njit
def norm_pdf(x):
    return 0.3989422804014327 * math.exp(-0.5 * x * x)


def get_gl_u(n_u):
    """Gauss-Legendre nodes and weights on u = cos(i) in [0, 1], returning (sin_i, weights)."""
    x, w = np.polynomial.legendre.leggauss(n_u)
    u = 0.5 * (x + 1.0)
    wu = 0.5 * w
    sin_i = np.sqrt(np.maximum(0.0, 1.0 - u * u))
    return sin_i.astype(np.float64), wu.astype(np.float64)


@njit
def ll_single_gauss_kamann_bug(vp, eps, mu, sig, sin_i, w_u):
    """Kamann+2025 Eq. (1)-(2): variance = eps^2 + sig^2 (missing sin^2 i, untruncated)."""
    n = len(vp)
    m = len(sin_i)
    total = 0.0
    for j in range(n):
        vtot = math.sqrt(eps[j] * eps[j] + sig * sig)
        inv_v = 1.0 / vtot
        p = 0.0
        for k in range(m):
            z = (vp[j] - mu * sin_i[k]) * inv_v
            p += w_u[k] * norm_pdf(z) * inv_v
        if p < 1e-300:
            return -1e30
        total += math.log(p)
    return total


@njit
def ll_single_gauss_exact_uncens(vp, eps, mu, sig, sin_i, w_u):
    """Exact marginal likelihood for V_eq ~ N_+(mu, sig^2), isotropic sin(i), uncensored."""
    n = len(vp)
    m = len(sin_i)
    r_ms = mu / sig
    phi_mu = 1.0 if r_ms > 6.0 else norm_cdf(r_ms)
    if phi_mu < 1e-12:
        return -1e30
    inv_phi_mu = 1.0 / phi_mu
    total = 0.0
    sig2 = sig * sig
    for j in range(n):
        ej = eps[j]
        ej2 = ej * ej
        vj = vp[j]
        p = 0.0
        for k in range(m):
            s = sin_i[k]
            vtot2 = ej2 + s * s * sig2
            vtot = math.sqrt(vtot2)
            z = (vj - s * mu) / vtot
            if z > 8.0 or z < -8.0:
                continue
            dens = norm_pdf(z) / vtot
            m_star = (mu * ej2 + s * vj * sig2) / vtot2
            s_star = (ej * sig) / vtot
            arg = m_star / s_star
            if arg < 6.0:
                dens *= norm_cdf(arg)
            p += w_u[k] * dens * inv_phi_mu
        if p < 1e-300:
            return -1e30
        total += math.log(p)
    return total


@njit
def build_projection_kernel(vp, eps, is_cens, v_floor, v_grid, sin_i, w_u):
    """
    Precompute exact N x N_V matrix K[j, q] = P(obs_j | V_eq = v_grid[q])
    marginalized over isotropic u = cos(i) in [0, 1] via Gauss-Legendre quadrature.
    """
    n = len(vp)
    nv = len(v_grid)
    m = len(sin_i)
    K = np.zeros((n, nv), dtype=np.float64)
    for j in range(n):
        ej = eps[j]
        inv_e = 1.0 / ej
        if is_cens[j]:
            for q in range(nv):
                vq = v_grid[q]
                acc = 0.0
                for k in range(m):
                    acc += w_u[k] * norm_cdf((v_floor - vq * sin_i[k]) * inv_e)
                K[j, q] = acc
        else:
            vj = vp[j]
            for q in range(nv):
                vq = v_grid[q]
                acc = 0.0
                for k in range(m):
                    acc += w_u[k] * norm_pdf((vj - vq * sin_i[k]) * inv_e) * inv_e
                K[j, q] = acc
    return K


@njit
def eval_lp_kernel_model(model_id, th, K, v_grid, w_v):
    """
    Fast Numba log-posterior evaluator on precomputed kernel K (N x N_V):
      model_id == 1: M1 Truncated Gaussian (mu, sig), prior box [0,400] x [5,200]
      model_id == 2: M2 Unimodal Beta (a, b, vmax), prior box [1,30] x [1,30] x [260,440]
      model_id == 3: M3 2-Component Truncated Gaussian (w1, mu1, sig1, mu2, sig2)
                     prior: w1 in [0.01,0.99], 0<=mu1<mu2<=400, sig1,sig2 in [5,150]
    """
    nv = len(v_grid)
    pv = np.zeros(nv, dtype=np.float64)
    log_prior = 0.0

    if model_id == 1:
        mu, sig = th[0], th[1]
        if mu < 0.0 or mu > 400.0 or sig < 5.0 or sig > 200.0:
            return -1e30
        inv_s = 1.0 / sig
        s_norm = 0.0
        for q in range(nv):
            z = (v_grid[q] - mu) * inv_s
            val = math.exp(-0.5 * z * z) * w_v[q]
            pv[q] = val
            s_norm += val
        if s_norm <= 1e-300:
            return -1e30
        inv_n = 1.0 / s_norm
        for q in range(nv):
            pv[q] *= inv_n
        log_prior = -math.log(400.0 * 195.0)

    elif model_id == 2:
        a, b, vmax = th[0], th[1], th[2]
        if a < 1.0 or a > 30.0 or b < 1.0 or b > 30.0 or vmax < 260.0 or vmax > 440.0:
            return -1e30
        am1 = a - 1.0
        bm1 = b - 1.0
        # Compute unnormalized log-pdf, shift by max for stability
        lmax = -1e30
        for q in range(nv):
            x = v_grid[q] / vmax
            if x > 1e-6 and x < 1.0 - 1e-6:
                lp = am1 * math.log(x) + bm1 * math.log(1.0 - x)
                pv[q] = lp
                if lp > lmax:
                    lmax = lp
            else:
                pv[q] = -1e30
        if lmax <= -1e29:
            return -1e30
        s_norm = 0.0
        for q in range(nv):
            if pv[q] > -1e20:
                val = math.exp(pv[q] - lmax) * w_v[q]
                pv[q] = val
                s_norm += val
            else:
                pv[q] = 0.0
        if s_norm <= 1e-300:
            return -1e30
        inv_n = 1.0 / s_norm
        for q in range(nv):
            pv[q] *= inv_n
        log_prior = -math.log(29.0 * 29.0 * 180.0)

    elif model_id == 3:
        w1, mu1, sig1, mu2, sig2 = th[0], th[1], th[2], th[3], th[4]
        if (w1 < 0.01 or w1 > 0.99 or mu1 < 0.0 or mu2 > 400.0 or mu1 >= mu2
                or sig1 < 5.0 or sig1 > 150.0 or sig2 < 5.0 or sig2 > 150.0):
            return -1e30
        inv_s1 = 1.0 / sig1
        inv_s2 = 1.0 / sig2
        n1 = 0.0
        n2 = 0.0
        p1 = np.zeros(nv, dtype=np.float64)
        p2 = np.zeros(nv, dtype=np.float64)
        for q in range(nv):
            z1 = (v_grid[q] - mu1) * inv_s1
            z2 = (v_grid[q] - mu2) * inv_s2
            v1 = math.exp(-0.5 * z1 * z1) * w_v[q]
            v2 = math.exp(-0.5 * z2 * z2) * w_v[q]
            p1[q] = v1
            p2[q] = v2
            n1 += v1
            n2 += v2
        if n1 <= 1e-300 or n2 <= 1e-300:
            return -1e30
        in1 = w1 / n1
        in2 = (1.0 - w1) / n2
        for q in range(nv):
            pv[q] = p1[q] * in1 + p2[q] * in2
        log_prior = -math.log(0.98 * 0.5 * 400.0 * 400.0 * 145.0 * 145.0)
    else:
        return -1e30

    n = K.shape[0]
    ll = 0.0
    for j in range(n):
        pr = 0.0
        for q in range(nv):
            pr += K[j, q] * pv[q]
        if pr <= 1e-300:
            return -1e30
        ll += math.log(pr)
    return ll + log_prior


@njit
def gw_mcmc_kernel(model_id, K, v_grid, w_v, pos_init, n_steps, burn, seed):
    """Numba-compiled Goodman-Weare affine-invariant ensemble sampler for kernel models 1, 2, 3."""
    np.random.seed(seed)
    n_walkers, ndim = pos_init.shape
    pos = pos_init.copy()
    lp = np.zeros(n_walkers, dtype=np.float64)
    for w in range(n_walkers):
        lp[w] = eval_lp_kernel_model(model_id, pos[w], K, v_grid, w_v)

    n_keep = n_steps - burn
    out_chain = np.zeros((n_keep, n_walkers, ndim), dtype=np.float64)
    out_lp = np.zeros((n_keep, n_walkers), dtype=np.float64)
    half = n_walkers // 2
    a_stretch = 2.0
    prop = np.zeros(ndim, dtype=np.float64)
    n_acc = 0
    n_tot = 0

    for step in range(n_steps):
        for grp in range(2):
            if grp == 0:
                a0, a1, c0, c1 = 0, half, half, n_walkers
            else:
                a0, a1, c0, c1 = half, n_walkers, 0, half
            for wi in range(a0, a1):
                cj = c0 + np.random.randint(0, c1 - c0)
                u = np.random.random()
                zi = ((a_stretch - 1.0) * u + 1.0) ** 2 / a_stretch
                for d in range(ndim):
                    prop[d] = pos[cj, d] + zi * (pos[wi, d] - pos[cj, d])
                lp_prop = eval_lp_kernel_model(model_id, prop, K, v_grid, w_v)
                n_tot += 1
                if lp_prop > -1e20:
                    log_acc = (ndim - 1) * math.log(zi) + lp_prop - lp[wi]
                    if log_acc >= 0.0 or math.log(np.random.random()) < log_acc:
                        for d in range(ndim):
                            pos[wi, d] = prop[d]
                        lp[wi] = lp_prop
                        n_acc += 1
        if step >= burn:
            idx = step - burn
            for w in range(n_walkers):
                for d in range(ndim):
                    out_chain[idx, w, d] = pos[w, d]
                out_lp[idx, w] = lp[w]
    return out_chain, out_lp, n_acc / max(n_tot, 1)


@njit
def gw_mcmc_single_analytic(use_bug, vp, eps, sin_i, w_u, pos_init, n_steps, burn, seed):
    """Numba-compiled Goodman-Weare sampler for Kamann-bug vs exact uncensored single-Gaussian."""
    np.random.seed(seed)
    n_walkers, ndim = pos_init.shape
    pos = pos_init.copy()
    lp = np.zeros(n_walkers, dtype=np.float64)
    for w in range(n_walkers):
        mu, sig = pos[w, 0], pos[w, 1]
        if 50.0 < mu < 450.0 and 3.0 < sig < 200.0:
            lp[w] = ll_single_gauss_kamann_bug(vp, eps, mu, sig, sin_i, w_u) if use_bug else ll_single_gauss_exact_uncens(vp, eps, mu, sig, sin_i, w_u)
        else:
            lp[w] = -1e30

    n_keep = n_steps - burn
    out_chain = np.zeros((n_keep, n_walkers, ndim), dtype=np.float64)
    half = n_walkers // 2
    a_stretch = 2.0
    prop = np.zeros(ndim, dtype=np.float64)

    for step in range(n_steps):
        for grp in range(2):
            a0, a1, c0, c1 = (0, half, half, n_walkers) if grp == 0 else (half, n_walkers, 0, half)
            for wi in range(a0, a1):
                cj = c0 + np.random.randint(0, c1 - c0)
                u = np.random.random()
                zi = ((a_stretch - 1.0) * u + 1.0) ** 2 / a_stretch
                prop[0] = pos[cj, 0] + zi * (pos[wi, 0] - pos[cj, 0])
                prop[1] = pos[cj, 1] + zi * (pos[wi, 1] - pos[cj, 1])
                if 50.0 < prop[0] < 450.0 and 3.0 < prop[1] < 200.0:
                    lp_prop = ll_single_gauss_kamann_bug(vp, eps, prop[0], prop[1], sin_i, w_u) if use_bug else ll_single_gauss_exact_uncens(vp, eps, prop[0], prop[1], sin_i, w_u)
                else:
                    lp_prop = -1e30
                if lp_prop > -1e20:
                    log_acc = (ndim - 1) * math.log(zi) + lp_prop - lp[wi]
                    if log_acc >= 0.0 or math.log(np.random.random()) < log_acc:
                        pos[wi, 0] = prop[0]
                        pos[wi, 1] = prop[1]
                        lp[wi] = lp_prop
        if step >= burn:
            idx = step - burn
            for w in range(n_walkers):
                out_chain[idx, w, 0] = pos[w, 0]
                out_chain[idx, w, 1] = pos[w, 1]
    return out_chain


@njit
def eval_is_batch(model_id, thetas, K, v_grid, w_v):
    m = thetas.shape[0]
    out = np.zeros(m, dtype=np.float64)
    for i in range(m):
        out[i] = eval_lp_kernel_model(model_id, thetas[i], K, v_grid, w_v)
    return out


def compute_split_rhat(post):
    """Split-Rhat across walkers (post shape: T x W x D)."""
    h = post.shape[0] // 2
    chains_split = np.concatenate([post[:h], post[h:2 * h]], axis=1)
    n_len = chains_split.shape[0]
    ch_means = chains_split.mean(axis=0)
    ch_vars = chains_split.var(axis=0, ddof=1)
    W = ch_vars.mean(axis=0)
    B = n_len * ch_means.var(axis=0, ddof=1)
    var_hat = ((n_len - 1.0) / n_len) * W + (1.0 / n_len) * B
    rhat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-15), 1.0))
    return float(np.max(rhat)), rhat.tolist()


def make_init_walkers(model_id, center, scale, K, v_grid, w_v, n_walkers, seed):
    rng = np.random.default_rng(seed)
    ndim = len(center)
    pos = np.zeros((n_walkers, ndim), dtype=np.float64)
    for w in range(n_walkers):
        ok = False
        for _ in range(500):
            cand = center + scale * rng.standard_normal(ndim)
            if eval_lp_kernel_model(model_id, cand, K, v_grid, w_v) > -1e20:
                pos[w] = cand
                ok = True
                break
        if not ok:
            pos[w] = center
    return pos


def pdf_trunc_gauss(v_grid, w_v, mu, sig):
    z = (v_grid - mu) / sig
    p = np.exp(-0.5 * z * z) * w_v
    return p / np.sum(p)


def pdf_beta(v_grid, w_v, a, b, vmax):
    x = v_grid / vmax
    mask = (x > 1e-6) & (x < 1.0 - 1e-6)
    p = np.zeros_like(v_grid)
    xm = x[mask]
    lp = (a - 1.0) * np.log(xm) + (b - 1.0) * np.log(1.0 - xm)
    lp -= np.max(lp)
    p[mask] = np.exp(lp) * w_v[mask]
    return p / np.sum(p)


def pdf_two_gauss(v_grid, w_v, w1, mu1, sig1, mu2, sig2):
    return w1 * pdf_trunc_gauss(v_grid, w_v, mu1, sig1) + (1.0 - w1) * pdf_trunc_gauss(v_grid, w_v, mu2, sig2)


def compute_waic(K, prob_vecs):
    L = np.maximum(prob_vecs @ K.T, 1e-300)
    logL = np.log(L)
    lppd = np.sum(logsumexp(logL, axis=0) - np.log(L.shape[0]))
    p_waic = np.sum(np.var(logL, axis=0, ddof=1))
    return float(-2.0 * (lppd - p_waic)), float(lppd), float(p_waic)


def estimate_log_evidence_is(model_id, samples, K, v_grid, w_v, n_is=6000, seed=123):
    rng = np.random.default_rng(seed)
    mu = samples.mean(axis=0)
    cov = np.cov(samples, rowvar=False)
    ndim = len(mu)
    cov = cov * 1.4 + np.eye(ndim) * 1e-6
    L = np.linalg.cholesky(cov)
    log_det = 2.0 * np.sum(np.log(np.diag(L)))
    df = 5.0
    z = rng.standard_normal((n_is, ndim))
    chi2 = rng.chisquare(df, size=n_is)
    scale = np.sqrt(df / chi2)
    thetas = mu + (z @ L.T) * scale[:, None]
    diff = thetas - mu
    y = np.linalg.solve(L, diff.T).T
    maha = np.sum(y * y, axis=1)
    log_q = (
        gammaln(0.5 * (df + ndim)) - gammaln(0.5 * df)
        - 0.5 * ndim * np.log(df * np.pi) - 0.5 * log_det
        - 0.5 * (df + ndim) * np.log1p(maha / df)
    )
    log_p = eval_is_batch(model_id, thetas, K, v_grid, w_v)
    valid = log_p > -1e20
    if valid.sum() < 20:
        return -np.inf, np.inf
    lw = log_p[valid] - log_q[valid]
    ln_z = float(logsumexp(lw) - np.log(n_is))
    w_norm = np.exp(lw - logsumexp(lw))
    ess = 1.0 / np.sum(w_norm ** 2)
    return ln_z, float(1.0 / np.sqrt(max(ess, 1.0)))


def fit_all_models(K, v_grid, w_v, vp_obs, eps_eff, v_floor, run_mcmc=True, n_steps=3000, seed=42, run_spline=True):
    N = K.shape[0]
    res = {"N": int(N), "frac_cens": float(np.mean(vp_obs <= v_floor))}

    # --- M1: 1-Gauss ---
    lp1_prior = -math.log(400.0 * 195.0)
    best1 = min(
        [minimize(lambda th: -eval_lp_kernel_model(1, np.asarray(th, float), K, v_grid, w_v), x0, method="Nelder-Mead")
         for x0 in [[220.0, 80.0], [290.0, 40.0], [140.0, 90.0]]],
        key=lambda r: r.fun,
    )
    ll1_max = float(-best1.fun - lp1_prior)
    bic1 = -2.0 * ll1_max + 2 * math.log(N)
    m1_out = {"map": best1.x.tolist(), "ll_max": ll1_max, "bic": float(bic1)}
    if run_mcmc:
        p0 = make_init_walkers(1, best1.x, np.array([5.0, 4.0]), K, v_grid, w_v, 32, seed)
        ch1, _, acc1 = gw_mcmc_kernel(1, K, v_grid, w_v, p0, n_steps, n_steps // 3, seed)
        rhat1, _ = compute_split_rhat(ch1)
        s1 = ch1.reshape(-1, 2)
        sub_i = np.linspace(0, len(s1) - 1, 500, dtype=int)
        pvecs1 = np.array([pdf_trunc_gauss(v_grid, w_v, a, b) for a, b in s1[sub_i]])
        waic1, _, _ = compute_waic(K, pvecs1)
        lnz1, lnz1_se = estimate_log_evidence_is(1, s1, K, v_grid, w_v, n_is=5000, seed=seed + 1)
        m1_out.update({
            "median": np.median(s1, axis=0).tolist(),
            "q16": np.percentile(s1, 16, axis=0).tolist(),
            "q84": np.percentile(s1, 84, axis=0).tolist(),
            "waic": waic1, "lnZ": lnz1, "lnZ_se": lnz1_se, "rhat_max": rhat1, "acc": float(acc1),
        })
    res["M1_1Gauss"] = m1_out

    # --- M2: Unimodal Beta ---
    lp2_prior = -math.log(29.0 * 29.0 * 180.0)
    best2 = min(
        [minimize(lambda th: -eval_lp_kernel_model(2, np.asarray(th, float), K, v_grid, w_v), x0, method="Nelder-Mead")
         for x0 in [[3.0, 1.5, 360.0], [5.0, 2.0, 380.0], [2.0, 2.0, 380.0], [1.5, 3.0, 360.0]]],
        key=lambda r: r.fun,
    )
    ll2_max = float(-best2.fun - lp2_prior)
    bic2 = -2.0 * ll2_max + 3 * math.log(N)
    m2_out = {"map": best2.x.tolist(), "ll_max": ll2_max, "bic": float(bic2)}
    if run_mcmc:
        p0 = make_init_walkers(2, best2.x, np.array([0.3, 0.2, 6.0]), K, v_grid, w_v, 32, seed + 10)
        ch2, _, acc2 = gw_mcmc_kernel(2, K, v_grid, w_v, p0, n_steps, n_steps // 3, seed + 10)
        rhat2, _ = compute_split_rhat(ch2)
        s2 = ch2.reshape(-1, 3)
        sub_i = np.linspace(0, len(s2) - 1, 500, dtype=int)
        pvecs2 = np.array([pdf_beta(v_grid, w_v, a, b, vm) for a, b, vm in s2[sub_i]])
        waic2, _, _ = compute_waic(K, pvecs2)
        lnz2, lnz2_se = estimate_log_evidence_is(2, s2, K, v_grid, w_v, n_is=5000, seed=seed + 11)
        m2_out.update({
            "median": np.median(s2, axis=0).tolist(),
            "q16": np.percentile(s2, 16, axis=0).tolist(),
            "q84": np.percentile(s2, 84, axis=0).tolist(),
            "waic": waic2, "lnZ": lnz2, "lnZ_se": lnz2_se, "rhat_max": rhat2, "acc": float(acc2),
        })
    res["M2_UnimodalBeta"] = m2_out

    # --- M3: Bimodal 2-Gauss ---
    lp3_prior = -math.log(0.98 * 0.5 * 400.0 * 400.0 * 145.0 * 145.0)
    inits3 = [
        [0.30, 80.0, 50.0, 300.0, 35.0],
        [0.40, 120.0, 60.0, 305.0, 30.0],
        [0.25, 40.0, 35.0, 290.0, 45.0],
        [0.50, 150.0, 70.0, 310.0, 25.0],
        [0.65, 90.0, 55.0, 260.0, 45.0],
    ]
    best3 = min(
        [minimize(lambda th: -eval_lp_kernel_model(3, np.asarray(th, float), K, v_grid, w_v), x0, method="Nelder-Mead", options={"maxiter": 3000}) for x0 in inits3],
        key=lambda r: r.fun,
    )
    ll3_max = float(-best3.fun - lp3_prior)
    bic3 = -2.0 * ll3_max + 5 * math.log(N)
    m3_out = {"map": best3.x.tolist(), "ll_max": ll3_max, "bic": float(bic3)}
    if run_mcmc:
        p0 = make_init_walkers(3, best3.x, np.array([0.03, 8.0, 6.0, 5.0, 4.0]), K, v_grid, w_v, 48, seed + 20)
        ch3, _, acc3 = gw_mcmc_kernel(3, K, v_grid, w_v, p0, n_steps, n_steps // 3, seed + 20)
        rhat3, _ = compute_split_rhat(ch3)
        s3 = ch3.reshape(-1, 5)
        sub_i = np.linspace(0, len(s3) - 1, 600, dtype=int)
        pvecs3 = np.array([pdf_two_gauss(v_grid, w_v, *row) for row in s3[sub_i]])
        waic3, _, _ = compute_waic(K, pvecs3)
        lnz3, lnz3_se = estimate_log_evidence_is(3, s3, K, v_grid, w_v, n_is=8000, seed=seed + 21)
        inter_m = (v_grid >= 100.0) & (v_grid <= 220.0)
        slow_m = v_grid < 100.0
        fast_m = v_grid > 220.0
        f_slow = pvecs3[:, slow_m].sum(axis=1)
        f_inter = pvecs3[:, inter_m].sum(axis=1)
        f_fast = pvecs3[:, fast_m].sum(axis=1)
        mean_v = pvecs3 @ v_grid
        m3_out.update({
            "median": np.median(s3, axis=0).tolist(),
            "q16": np.percentile(s3, 16, axis=0).tolist(),
            "q84": np.percentile(s3, 84, axis=0).tolist(),
            "waic": waic3, "lnZ": lnz3, "lnZ_se": lnz3_se, "rhat_max": rhat3, "acc": float(acc3),
            "mean_Veq": [float(np.median(mean_v)), float(np.percentile(mean_v, 16)), float(np.percentile(mean_v, 84))],
            "f_slow_lt100": [float(np.median(f_slow)), float(np.percentile(f_slow, 16)), float(np.percentile(f_slow, 84))],
            "f_inter_100_220": [float(np.median(f_inter)), float(np.percentile(f_inter, 16)), float(np.percentile(f_inter, 84))],
            "f_fast_gt220": [float(np.median(f_fast)), float(np.percentile(f_fast, 16)), float(np.percentile(f_fast, 84))],
        })
    res["M3_2Gauss"] = m3_out

    # --- M4: Non-parametric Penalized Log-Spline Density (analytical gradient BFGS -> ultra-fast!) ---
    if run_spline:
        n_knots = 16
        knots = np.linspace(0.0, v_grid[-1], n_knots)
        B = np.zeros((len(v_grid), n_knots))
        for i_k in range(n_knots):
            if i_k > 0:
                left = (v_grid >= knots[i_k - 1]) & (v_grid <= knots[i_k])
                B[left, i_k] = (v_grid[left] - knots[i_k - 1]) / (knots[i_k] - knots[i_k - 1])
            if i_k < n_knots - 1:
                right = (v_grid >= knots[i_k]) & (v_grid <= knots[i_k + 1])
                B[right, i_k] = (knots[i_k + 1] - v_grid[right]) / (knots[i_k + 1] - knots[i_k])
        D2 = np.diff(np.eye(n_knots), n=2, axis=0)
        P_mat = D2.T @ D2

        def fit_spline_on_K(K_sub, lam, c0=None):
            def obj_and_grad(c):
                c_full = np.empty(n_knots)
                c_full[0] = 0.0
                c_full[1:] = c
                lp = B @ c_full
                lp -= np.max(lp)
                p = np.exp(lp) * w_v
                p /= np.sum(p)
                probs = np.maximum(K_sub @ p, 1e-300)
                ll = np.sum(np.log(probs))
                pen = 0.5 * lam * (c_full @ (P_mat @ c_full))
                # Analytical gradient d(-ll)/dc_k:
                # d(p_q)/d(c_k) = p_q * (B[q,k] - sum_r p_r B[r,k])
                # d(ll)/d(c_k) = sum_j (K_j . (p * B[:,k])) / probs_j - N * (p . B[:,k])
                wt = (1.0 / probs) @ K_sub  # (N_V,)
                g_ll = (wt * p) @ B - K_sub.shape[0] * (p @ B)
                g_pen = lam * (P_mat @ c_full)
                return float(-ll + pen), (-g_ll + g_pen)[1:]

            r = minimize(obj_and_grad, np.zeros(n_knots - 1) if c0 is None else c0, jac=True, method="BFGS")
            c_full = np.concatenate([[0.0], r.x])
            lp = B @ c_full
            lp -= np.max(lp)
            p = np.exp(lp) * w_v
            p /= np.sum(p)
            return p, r.x

        rng_cv = np.random.default_rng(seed + 99)
        perm = rng_cv.permutation(N)
        folds = np.array_split(perm, 5)
        best_lam, best_cv = 4.0, -np.inf
        for lam in [0.5, 2.0, 6.0, 20.0, 60.0]:
            cv_ll = 0.0
            for fi in range(5):
                val_i = folds[fi]
                tr_i = np.concatenate([folds[j] for j in range(5) if j != fi])
                p_tr, _ = fit_spline_on_K(K[tr_i], lam)
                cv_ll += np.sum(np.log(np.maximum(K[val_i] @ p_tr, 1e-300)))
            if cv_ll > best_cv:
                best_cv = cv_ll
                best_lam = lam
        p_sp, c_hat = fit_spline_on_K(K, best_lam)
        ll4 = float(np.sum(np.log(np.maximum(K @ p_sp, 1e-300))))
        boot_p = np.zeros((60, len(v_grid)))
        for bi in range(60):
            bidx = rng_cv.integers(0, N, size=N)
            boot_p[bi], _ = fit_spline_on_K(K[bidx], best_lam, c0=c_hat)
        dens_sp = p_sp / w_v
        inter_m = (v_grid >= 100.0) & (v_grid <= 220.0)
        slow_m = v_grid < 100.0
        fast_m = v_grid > 220.0
        peaks = [float(v_grid[q]) for q in range(2, len(v_grid) - 2) if dens_sp[q] > dens_sp[q - 1] and dens_sp[q] > dens_sp[q + 1] and dens_sp[q] > 0.1 * np.max(dens_sp)]
        res["M4_Spline"] = {
            "best_lam": float(best_lam),
            "ll_max": ll4,
            "modes_Veq": peaks,
            "mean_Veq": float(np.dot(p_sp, v_grid)),
            "f_slow_lt100": [float(p_sp[slow_m].sum()), float(np.percentile(boot_p[:, slow_m].sum(axis=1), 16)), float(np.percentile(boot_p[:, slow_m].sum(axis=1), 84))],
            "f_inter_100_220": [float(p_sp[inter_m].sum()), float(np.percentile(boot_p[:, inter_m].sum(axis=1), 16)), float(np.percentile(boot_p[:, inter_m].sum(axis=1), 84))],
            "f_fast_gt220": [float(p_sp[fast_m].sum()), float(np.percentile(boot_p[:, fast_m].sum(axis=1), 16)), float(np.percentile(boot_p[:, fast_m].sum(axis=1), 84))],
            "v_grid_22": np.linspace(0, 420, 22).tolist(),
            "pdf_at_22": np.interp(np.linspace(0, 420, 22), v_grid, dens_sp).tolist(),
            "pdf_q16_22": np.interp(np.linspace(0, 420, 22), v_grid, np.percentile(boot_p / w_v, 16, axis=0)).tolist(),
            "pdf_q84_22": np.interp(np.linspace(0, 420, 22), v_grid, np.percentile(boot_p / w_v, 84, axis=0)).tolist(),
        }

    # --- Posterior Predictive KS test ---
    rng_ppc = np.random.default_rng(seed + 777)
    models_ppc = [
        ("M1_1Gauss", pdf_trunc_gauss(v_grid, w_v, *best1.x)),
        ("M2_UnimodalBeta", pdf_beta(v_grid, w_v, *best2.x)),
        ("M3_2Gauss", pdf_two_gauss(v_grid, w_v, *best3.x)),
    ]
    if run_spline:
        models_ppc.append(("M4_Spline", p_sp))
    for mname, pv in models_ppc:
        n_sim = 20000
        v_draw = rng_ppc.choice(v_grid, size=n_sim, p=pv)
        u_draw = rng_ppc.random(n_sim)
        s_draw = np.sqrt(1.0 - u_draw * u_draw)
        e_draw = rng_ppc.choice(eps_eff, size=n_sim)
        vp_sim = v_draw * s_draw + rng_ppc.normal(0.0, e_draw)
        vp_sim_cens = np.where(vp_sim <= v_floor, 0.5 * v_floor, vp_sim)
        vp_obs_cens = np.where(vp_obs <= v_floor, 0.5 * v_floor, vp_obs)
        ks_stat, ks_p = kstest(vp_obs_cens, vp_sim_cens)
        res[mname]["ppc_ks_stat"] = float(ks_stat)
        res[mname]["ppc_ks_p"] = float(ks_p)
        res[mname]["ppc_frac_cens"] = float(np.mean(vp_sim <= v_floor))

    res["dBIC_M1_minus_M3"] = float(bic1 - bic3)
    res["dBIC_M2_minus_M3"] = float(bic2 - bic3)
    if run_mcmc:
        res["dWAIC_M1_minus_M3"] = float(res["M1_1Gauss"]["waic"] - res["M3_2Gauss"]["waic"])
        res["dWAIC_M2_minus_M3"] = float(res["M2_UnimodalBeta"]["waic"] - res["M3_2Gauss"]["waic"])
        res["lnB_M3_over_M1"] = float(res["M3_2Gauss"]["lnZ"] - res["M1_1Gauss"]["lnZ"])
        res["lnB_M3_over_M2"] = float(res["M3_2Gauss"]["lnZ"] - res["M2_UnimodalBeta"]["lnZ"])
    return res


def prepare_obs_arrays(df, v_floor=30.0):
    vp = df["vsini"].values.astype(np.float64)
    ev = df["e_vsini"].values.astype(np.float64)
    good_e = ev[(vp > 50.0) & np.isfinite(ev) & (ev > 2.0) & (ev < 100.0)]
    med_e = float(np.median(good_e)) if len(good_e) >= 5 else 22.0
    is_cens = (vp <= v_floor).astype(np.bool_)
    eps = np.where(is_cens, med_e, np.where(np.isfinite(ev) & (ev >= 2.0) & (ev <= 120.0), ev, med_e))
    return vp, eps, is_cens, med_e


def audit_kamann_variance_bug(n_u=64):
    sin_i, w_u = get_gl_u(n_u)
    audit = {"synthetic_benchmark": [], "real_rms": {}}
    rng = np.random.default_rng(2026)

    for mu_true, sig_true, n_syn in [(300.0, 35.0, 300), (300.0, 60.0, 300), (300.0, 35.0, 3000), (300.0, 60.0, 3000)]:
        n_rep = 20 if n_syn == 300 else 3
        mb, sb, me, se = [], [], [], []
        for _ in range(n_rep):
            veq = np.abs(rng.normal(mu_true, sig_true, size=n_syn))
            u = rng.random(n_syn)
            vp = veq * np.sqrt(1.0 - u * u) + rng.normal(0.0, 20.0, size=n_syn)
            eps = np.full(n_syn, 20.0)
            rb = minimize(lambda th: -ll_single_gauss_kamann_bug(vp, eps, th[0], th[1], sin_i, w_u) if (50 < th[0] < 450 and 3 < th[1] < 200) else 1e30, [mu_true, sig_true], method="Nelder-Mead")
            re = minimize(lambda th: -ll_single_gauss_exact_uncens(vp, eps, th[0], th[1], sin_i, w_u) if (50 < th[0] < 450 and 3 < th[1] < 200) else 1e30, [mu_true, sig_true], method="Nelder-Mead")
            mb.append(rb.x[0]); sb.append(rb.x[1]); me.append(re.x[0]); se.append(re.x[1])
        audit["synthetic_benchmark"].append({
            "mu_true": mu_true, "sig_true": sig_true, "N": n_syn, "n_rep": n_rep,
            "kamann_bug_mu": [float(np.mean(mb)), float(np.std(mb))],
            "kamann_bug_sig": [float(np.mean(sb)), float(np.std(sb))],
            "exact_mu": [float(np.mean(me)), float(np.std(me))],
            "exact_sig": [float(np.mean(se)), float(np.std(se))],
            "sig_bias_pct_bug": float(100.0 * (np.mean(sb) - sig_true) / sig_true),
            "sig_bias_pct_exact": float(100.0 * (np.mean(se) - sig_true) / sig_true),
        })

    v_grid = np.linspace(0.5, 420.5, 200)
    w_v = np.full_like(v_grid, v_grid[1] - v_grid[0])
    for cl in ["ngc1866", "ngc1856"]:
        df = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_spec_phot_joined.csv"))
        rms = df[df["is_clean_ms"] & (df["F438W_corr"] >= 19.0) & (df["F438W_corr"] <= 20.0) & (df["Delta_UB"] >= 0.4) & (df["Delta_UB"] <= 1.0)].copy()
        vp, eps, is_cens, _ = prepare_obs_arrays(rms, v_floor=30.0)
        rms_hi = rms[rms["e_vsini"].notna() & (rms["e_vsini"] < 60.0)]
        vp_h, eps_h, is_cens_h, _ = prepare_obs_arrays(rms_hi, v_floor=30.0)

        cl_res = {}
        for tag, v_arr, e_arr, c_arr in [("all_clean_rMS", vp, eps, is_cens), ("e_vsini_lt60_rMS", vp_h, eps_h, is_cens_h)]:
            rng_i = np.random.default_rng(101)
            p0_a = np.array([300.0, 38.0]) + np.array([5.0, 4.0]) * rng_i.standard_normal((24, 2))
            ch_b = gw_mcmc_single_analytic(True, v_arr, e_arr, sin_i, w_u, p0_a, 1500, 500, 101)
            ch_eu = gw_mcmc_single_analytic(False, v_arr, e_arr, sin_i, w_u, p0_a, 1500, 500, 102)
            K_c = build_projection_kernel(v_arr, e_arr, c_arr, 30.0, v_grid, sin_i, w_u)
            m_full = fit_all_models(K_c, v_grid, w_v, v_arr, e_arr, 30.0, run_mcmc=True, n_steps=2000, seed=103, run_spline=False)

            def summ_ch(ch):
                rh, _ = compute_split_rhat(ch)
                s = ch.reshape(-1, 2)
                return {
                    "mu": [float(np.median(s[:, 0])), float(np.percentile(s[:, 0], 16)), float(np.percentile(s[:, 0], 84))],
                    "sig": [float(np.median(s[:, 1])), float(np.percentile(s[:, 1], 16)), float(np.percentile(s[:, 1], 84))],
                    "rhat_max": rh,
                }

            cl_res[tag] = {
                "N": int(len(v_arr)),
                "N_cens_lt30": int(c_arr.sum()),
                "kamann_bug_uncens": summ_ch(ch_b),
                "exact_uncens": summ_ch(ch_eu),
                "exact_cens30": {
                    "mu": [m_full["M1_1Gauss"]["median"][0], m_full["M1_1Gauss"]["q16"][0], m_full["M1_1Gauss"]["q84"][0]],
                    "sig": [m_full["M1_1Gauss"]["median"][1], m_full["M1_1Gauss"]["q16"][1], m_full["M1_1Gauss"]["q84"][1]],
                    "rhat_max": m_full["M1_1Gauss"]["rhat_max"],
                },
                "rMS_2Gauss_vs_1Gauss": {
                    "dBIC_1_minus_2": m_full["dBIC_M1_minus_M3"],
                    "lnB_2_over_1": m_full["lnB_M3_over_M1"],
                    "M3_median": m_full["M3_2Gauss"]["median"],
                    "M3_q16": m_full["M3_2Gauss"]["q16"],
                    "M3_q84": m_full["M3_2Gauss"]["q84"],
                },
            }
        audit["real_rms"][cl] = cl_res
    return audit


def run_convergence_and_mock_tests():
    conv = {"quadrature_and_grid": [], "mcmc_length_convergence": [], "v_floor_sensitivity": [], "quality_cut_sensitivity": [], "mock_injection_recovery": []}
    df = pd.read_csv(os.path.join(DATA_DIR, "ngc1866_spec_phot_joined.csv"))
    sub = df[df["is_clean_ms"] & (df["F438W_corr"] >= 19.0) & (df["F438W_corr"] <= 20.0)].copy()
    vp, eps, is_cens, _ = prepare_obs_arrays(sub, v_floor=30.0)

    # 1. Quadrature & V_grid convergence (including one size BEYOND fiducial N_u=64, N_V=200 -> 128/200 and 256/400)
    for n_u, n_v in [(16, 100), (32, 100), (64, 200), (128, 200), (256, 400)]:
        sin_i, w_u = get_gl_u(n_u)
        v_grid = np.linspace(0.5, 420.5, n_v)
        w_v = np.full_like(v_grid, v_grid[1] - v_grid[0])
        K = build_projection_kernel(vp, eps, is_cens, 30.0, v_grid, sin_i, w_u)
        r = fit_all_models(K, v_grid, w_v, vp, eps, 30.0, run_mcmc=False, seed=42, run_spline=False)
        conv["quadrature_and_grid"].append({
            "N_u": n_u, "N_V": n_v,
            "ll_M1": r["M1_1Gauss"]["ll_max"],
            "ll_M2": r["M2_UnimodalBeta"]["ll_max"],
            "ll_M3": r["M3_2Gauss"]["ll_max"],
            "dBIC_M1_M3": r["dBIC_M1_minus_M3"],
            "dBIC_M2_M3": r["dBIC_M2_minus_M3"],
            "M3_map": r["M3_2Gauss"]["map"],
        })

    # 2. MCMC length convergence (1500 -> 3000 -> 6000 steps)
    sin_i, w_u = get_gl_u(64)
    v_grid = np.linspace(0.5, 420.5, 200)
    w_v = np.full_like(v_grid, v_grid[1] - v_grid[0])
    K64 = build_projection_kernel(vp, eps, is_cens, 30.0, v_grid, sin_i, w_u)
    for nst in [1500, 3000, 6000]:
        r = fit_all_models(K64, v_grid, w_v, vp, eps, 30.0, run_mcmc=True, n_steps=nst, seed=42, run_spline=False)
        conv["mcmc_length_convergence"].append({
            "n_steps": nst,
            "rhat_M1": r["M1_1Gauss"]["rhat_max"],
            "rhat_M2": r["M2_UnimodalBeta"]["rhat_max"],
            "rhat_M3": r["M3_2Gauss"]["rhat_max"],
            "lnB_M3_M1": r["lnB_M3_over_M1"],
            "lnB_M3_M2": r["lnB_M3_over_M2"],
            "M3_median": r["M3_2Gauss"]["median"],
            "M3_mean_Veq": r["M3_2Gauss"]["mean_Veq"][0],
        })

    # 3. V_floor sensitivity (0, 20, 30, 40 km/s)
    for vf in [0.0, 20.0, 30.0, 40.0]:
        vp_f, eps_f, cens_f, _ = prepare_obs_arrays(sub, v_floor=vf)
        K = build_projection_kernel(vp_f, eps_f, cens_f, vf, v_grid, sin_i, w_u)
        r = fit_all_models(K, v_grid, w_v, vp_f, eps_f, vf, run_mcmc=False, seed=42, run_spline=True)
        conv["v_floor_sensitivity"].append({
            "V_floor": vf, "N_cens": int(cens_f.sum()),
            "dBIC_M1_M3": r["dBIC_M1_minus_M3"], "dBIC_M2_M3": r["dBIC_M2_minus_M3"],
            "M3_map": r["M3_2Gauss"]["map"],
            "M4_f_slow": r["M4_Spline"]["f_slow_lt100"][0],
            "M4_f_inter": r["M4_Spline"]["f_inter_100_220"][0],
            "M4_f_fast": r["M4_Spline"]["f_fast_gt220"][0],
        })

    # 4. Quality cut sensitivity (both clusters, 19<F438W<20)
    for cl in ["ngc1866", "ngc1856"]:
        dfc = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_spec_phot_joined.csv"))
        base = dfc[dfc["pm_member"] & dfc["rv_member"] & (dfc["Success"] == True) & dfc["vsini"].notna() & (dfc["Be"] == False) & (dfc["shell"] == False) & (dfc["F438W_corr"] >= 19.0) & (dfc["F438W_corr"] <= 20.0) & (dfc["Delta_UB"] > -0.2) & (dfc["Delta_UB"] < 1.2)]
        for qname, qmask in [
            ("all_Success", np.ones(len(base), dtype=bool)),
            ("e_Teff<500_fiducial", (base["e_Teff"].notna() & (base["e_Teff"] < 500)).values),
            ("e_Teff<300_strict", (base["e_Teff"].notna() & (base["e_Teff"] < 300)).values),
        ]:
            s = base[qmask]
            vp_q, eps_q, cens_q, _ = prepare_obs_arrays(s, v_floor=30.0)
            K = build_projection_kernel(vp_q, eps_q, cens_q, 30.0, v_grid, sin_i, w_u)
            r = fit_all_models(K, v_grid, w_v, vp_q, eps_q, 30.0, run_mcmc=False, seed=42, run_spline=True)
            conv["quality_cut_sensitivity"].append({
                "cluster": cl, "cut": qname, "N": int(len(s)),
                "dBIC_M1_M3": r["dBIC_M1_minus_M3"], "dBIC_M2_M3": r["dBIC_M2_minus_M3"],
                "M3_map": r["M3_2Gauss"]["map"],
                "M4_f_slow": r["M4_Spline"]["f_slow_lt100"][0],
                "M4_f_inter": r["M4_Spline"]["f_inter_100_220"][0],
                "M4_f_fast": r["M4_Spline"]["f_fast_gt220"][0],
            })

    # 5. Mock-injection recovery tests (3 ground truths, N=464)
    rng = np.random.default_rng(7777)
    n_mock = 464
    mocks = [
        ("MockA_TrueUnimodalBeta", lambda n: 360.0 * rng.beta(3.5, 1.4, size=n)),
        ("MockB_TrueBimodalClean", lambda n: np.where(rng.random(n) < 0.30, np.abs(rng.normal(70.0, 30.0, n)), np.abs(rng.normal(300.0, 30.0, n)))),
        ("MockC_TrueBroadPlusPileup", lambda n: np.where(rng.random(n) < 0.45, rng.uniform(20.0, 260.0, n), np.abs(rng.normal(305.0, 25.0, n)))),
    ]
    for mlabel, sampler in mocks:
        veq_true = sampler(n_mock)
        u = rng.random(n_mock)
        vp_raw = veq_true * np.sqrt(1.0 - u * u) + rng.normal(0.0, 22.0, size=n_mock)
        vp_m = np.maximum(vp_raw, 0.5)
        eps_m = np.full(n_mock, 22.0)
        cens_m = (vp_m <= 30.0).astype(np.bool_)
        K_m = build_projection_kernel(vp_m, eps_m, cens_m, 30.0, v_grid, sin_i, w_u)
        r_m = fit_all_models(K_m, v_grid, w_v, vp_m, eps_m, 30.0, run_mcmc=True, n_steps=2500, seed=55, run_spline=True)
        conv["mock_injection_recovery"].append({
            "label": mlabel,
            "true_f_slow": float(np.mean(veq_true < 100.0)),
            "true_f_inter": float(np.mean((veq_true >= 100.0) & (veq_true <= 220.0))),
            "true_f_fast": float(np.mean(veq_true > 220.0)),
            "true_mean_Veq": float(np.mean(veq_true)),
            "rec_M3_f_slow": r_m["M3_2Gauss"]["f_slow_lt100"][0],
            "rec_M3_f_inter": r_m["M3_2Gauss"]["f_inter_100_220"][0],
            "rec_M3_f_fast": r_m["M3_2Gauss"]["f_fast_gt220"][0],
            "rec_M4_f_inter": r_m["M4_Spline"]["f_inter_100_220"][0],
            "dBIC_M1_M3": r_m["dBIC_M1_minus_M3"],
            "dBIC_M2_M3": r_m["dBIC_M2_minus_M3"],
            "lnB_M3_M1": r_m["lnB_M3_over_M1"],
            "lnB_M3_M2": r_m["lnB_M3_over_M2"],
            "M3_median": r_m["M3_2Gauss"]["median"],
        })
    return conv


def main():
    t0 = time.time()
    print("Running Part 1A: Kamann+2025 Eq. (1)-(2) variance-error audit...", flush=True)
    audit = audit_kamann_variance_bug(n_u=64)
    print(f"  Part 1A done in {time.time() - t0:.1f}s", flush=True)

    sin_i, w_u = get_gl_u(64)
    v_grid = np.linspace(0.5, 420.5, 200)
    w_v = np.full_like(v_grid, v_grid[1] - v_grid[0])

    full_results = {"kamann_audit": audit, "clusters": {}}

    for cl in ["ngc1866", "ngc1856"]:
        tc = time.time()
        print(f"\nRunning Part 1B: Full-MS, Mass, Colour, and Radial deprojection for {cl.upper()}...", flush=True)
        df = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_spec_phot_joined.csv"))
        cms = df[df["is_clean_ms"]].copy()
        cl_out = {"full_ms_19_20": {}, "mass_bins": [], "colour_slices_19_20": [], "radial_bins_19_20": [], "radial_bins_19_21": []}

        # 1. Primary split-MS bin: 19 < F438W < 20
        sub19 = cms[(cms["F438W_corr"] >= 19.0) & (cms["F438W_corr"] <= 20.0)]
        vp, eps, is_cens, med_e = prepare_obs_arrays(sub19, v_floor=30.0)
        K19 = build_projection_kernel(vp, eps, is_cens, 30.0, v_grid, sin_i, w_u)
        cl_out["full_ms_19_20"] = fit_all_models(K19, v_grid, w_v, vp, eps, 30.0, run_mcmc=True, n_steps=3000, seed=201)
        cl_out["full_ms_19_20"]["med_mass_Msun"] = float(sub19["M_mist_v0"].median())
        cl_out["full_ms_19_20"]["med_Vcrit"] = float(sub19["Vcrit_mist_v0"].median())

        # Include Be stars as right-censored V_eq >= 0.8 * V_crit
        sub19_be = df[df["is_ms_incl_be"] & (df["F438W_corr"] >= 19.0) & (df["F438W_corr"] <= 20.0)]
        n_be19 = int((sub19_be["Be"] == True).sum())
        if n_be19 > 0:
            v_thr = 0.8 * float(sub19_be["Vcrit_mist_v0"].median())
            be_row = (v_grid >= v_thr).astype(np.float64)
            K19_be = np.vstack([K19, np.tile(be_row, (n_be19, 1))])
            r_be = fit_all_models(K19_be, v_grid, w_v, np.concatenate([vp, np.full(n_be19, v_thr)]), np.concatenate([eps, np.full(n_be19, med_e)]), 30.0, run_mcmc=True, n_steps=2500, seed=202, run_spline=False)
            cl_out["full_ms_19_20_incl_Be_rightcens"] = {
                "N_nonBe": int(len(sub19)), "N_Be": n_be19, "v_thresh_Be": v_thr,
                "dBIC_M1_M3": r_be["dBIC_M1_minus_M3"], "dBIC_M2_M3": r_be["dBIC_M2_minus_M3"],
                "lnB_M3_M1": r_be["lnB_M3_over_M1"], "lnB_M3_M2": r_be["lnB_M3_over_M2"],
                "M3_median": r_be["M3_2Gauss"]["median"], "M3_mean_Veq": r_be["M3_2Gauss"]["mean_Veq"],
                "M3_f_slow": r_be["M3_2Gauss"]["f_slow_lt100"], "M3_f_inter": r_be["M3_2Gauss"]["f_inter_100_220"], "M3_f_fast": r_be["M3_2Gauss"]["f_fast_gt220"],
            }

        # 2. Mass / magnitude bins
        for mlo, mhi in [(18.0, 19.0), (19.0, 20.0), (20.0, 21.0), (21.0, 22.0)]:
            sm = cms[(cms["F438W_corr"] >= mlo) & (cms["F438W_corr"] < mhi)]
            sm_be = df[df["is_ms_incl_be"] & (df["F438W_corr"] >= mlo) & (df["F438W_corr"] < mhi)]
            n_be = int((sm_be["Be"] == True).sum())
            if len(sm) < 30:
                continue
            vp_m, eps_m, cens_m, med_em = prepare_obs_arrays(sm, v_floor=30.0)
            Km = build_projection_kernel(vp_m, eps_m, cens_m, 30.0, v_grid, sin_i, w_u)
            rm = fit_all_models(Km, v_grid, w_v, vp_m, eps_m, 30.0, run_mcmc=True, n_steps=2500, seed=300 + int(mlo))
            entry = {
                "F438W_bin": [mlo, mhi],
                "M_med_Msun": float(sm["M_mist_v0"].median()),
                "M_range_Msun": [float(sm["M_mist_v0"].quantile(0.1)), float(sm["M_mist_v0"].quantile(0.9))],
                "Vcrit_med": float(sm["Vcrit_mist_v0"].median()),
                "N_clean": int(len(sm)), "N_Be": n_be, "f_Be": float(n_be / max(len(sm_be), 1)),
                "fit": rm,
            }
            if n_be >= 5:
                v_thr = 0.8 * float(sm_be["Vcrit_mist_v0"].median())
                be_row = (v_grid >= v_thr).astype(np.float64)
                Km_be = np.vstack([Km, np.tile(be_row, (n_be, 1))])
                rm_be = fit_all_models(Km_be, v_grid, w_v, np.concatenate([vp_m, np.full(n_be, v_thr)]), np.concatenate([eps_m, np.full(n_be, med_em)]), 30.0, run_mcmc=True, n_steps=2500, seed=350 + int(mlo), run_spline=False)
                entry["fit_incl_Be"] = {
                    "M3_median": rm_be["M3_2Gauss"]["median"],
                    "mean_Veq": rm_be["M3_2Gauss"]["mean_Veq"],
                    "f_slow_lt100": rm_be["M3_2Gauss"]["f_slow_lt100"],
                    "f_inter_100_220": rm_be["M3_2Gauss"]["f_inter_100_220"],
                    "f_fast_gt220": rm_be["M3_2Gauss"]["f_fast_gt220"],
                    "dBIC_M1_M3": rm_be["dBIC_M1_minus_M3"],
                    "dBIC_M2_M3": rm_be["dBIC_M2_minus_M3"],
                }
            cl_out["mass_bins"].append(entry)

        # 3. Colour slices at 19 < F438W < 20
        for dlo, dhi, cname in [(-0.2, 0.25, "bMS_core"), (0.25, 0.50, "intermediate_valley"), (0.50, 0.75, "rMS_core"), (0.75, 1.05, "rMS_red_edge")]:
            sc = sub19[(sub19["Delta_UB"] >= dlo) & (sub19["Delta_UB"] < dhi)]
            if len(sc) < 20:
                continue
            vp_c, eps_c, cens_c, _ = prepare_obs_arrays(sc, v_floor=30.0)
            Kc = build_projection_kernel(vp_c, eps_c, cens_c, 30.0, v_grid, sin_i, w_u)
            rc = fit_all_models(Kc, v_grid, w_v, vp_c, eps_c, 30.0, run_mcmc=True, n_steps=2500, seed=400)
            cl_out["colour_slices_19_20"].append({
                "name": cname, "Delta_UB_bin": [dlo, dhi], "N": int(len(sc)),
                "obs_mean_vsini": float(vp_c.mean()), "obs_med_vsini": float(np.median(vp_c)),
                "M1_median": rc["M1_1Gauss"]["median"], "M1_q16": rc["M1_1Gauss"]["q16"], "M1_q84": rc["M1_1Gauss"]["q84"],
                "M3_median": rc["M3_2Gauss"]["median"],
                "M3_mean_Veq": rc["M3_2Gauss"]["mean_Veq"],
                "M3_f_slow": rc["M3_2Gauss"]["f_slow_lt100"],
                "M3_f_inter": rc["M3_2Gauss"]["f_inter_100_220"],
                "M3_f_fast": rc["M3_2Gauss"]["f_fast_gt220"],
                "M4_f_slow": rc["M4_Spline"]["f_slow_lt100"],
                "M4_f_inter": rc["M4_Spline"]["f_inter_100_220"],
                "M4_f_fast": rc["M4_Spline"]["f_fast_gt220"],
                "dBIC_M1_M3": rc["dBIC_M1_minus_M3"],
                "lnB_M3_M1": rc["lnB_M3_over_M1"],
            })

        # 4. Radial bins
        for rtag, rsub in [("radial_bins_19_20", sub19), ("radial_bins_19_21", cms[(cms["F438W_corr"] >= 19.0) & (cms["F438W_corr"] <= 21.0)])]:
            q33, q67 = np.percentile(rsub["r_arcsec"], [33.3, 66.7])
            rmed = float(np.median(rsub["r_arcsec"]))
            for rlabel, lo, hi in [("inner_half", 0.0, rmed), ("outer_half", rmed, 999.0), ("T1_inner", 0.0, q33), ("T2_mid", q33, q67), ("T3_outer", q67, 999.0)]:
                sr = rsub[(rsub["r_arcsec"] >= lo) & (rsub["r_arcsec"] < hi)]
                vp_r, eps_r, cens_r, _ = prepare_obs_arrays(sr, v_floor=30.0)
                Kr = build_projection_kernel(vp_r, eps_r, cens_r, 30.0, v_grid, sin_i, w_u)
                rr = fit_all_models(Kr, v_grid, w_v, vp_r, eps_r, 30.0, run_mcmc=True, n_steps=2000, seed=500, run_spline=False)
                cl_out[rtag].append({
                    "bin": rlabel, "r_arcsec_range": [float(sr["r_arcsec"].min()), float(sr["r_arcsec"].max())],
                    "r_med_arcsec": float(sr["r_arcsec"].median()), "N": int(len(sr)),
                    "obs_med_vsini": float(np.median(vp_r)), "obs_frac_bMS_lt04": float((sr["Delta_UB"] < 0.4).mean()),
                    "M3_mean_Veq": rr["M3_2Gauss"]["mean_Veq"],
                    "M3_f_slow": rr["M3_2Gauss"]["f_slow_lt100"],
                    "M3_f_inter": rr["M3_2Gauss"]["f_inter_100_220"],
                    "M3_f_fast": rr["M3_2Gauss"]["f_fast_gt220"],
                    "M3_median": rr["M3_2Gauss"]["median"],
                })

        full_results["clusters"][cl] = cl_out
        print(f"  {cl.upper()} done in {time.time() - tc:.1f}s", flush=True)

    tc = time.time()
    print("\nRunning Part 1C: Convergence & mock-injection recovery suite...", flush=True)
    full_results["convergence_and_mocks"] = run_convergence_and_mock_tests()
    print(f"  Part 1C done in {time.time() - tc:.1f}s (total {time.time() - t0:.1f}s)", flush=True)

    out_path = os.path.join(OUT_DIR, "part1_deprojection_results.json")
    with open(out_path, "w") as f:
        json.dump(full_results, f, indent=2)
    print(f"\nSaved Part 1 results to {out_path}", flush=True)

    # Concise console summary
    print("\n================ KEY PART 1 RESULTS ================")
    print("1. Kamann+2025 Eq. (1)-(2) Synthetic Bias:")
    for row in audit["synthetic_benchmark"]:
        print(f"   True=({row['mu_true']},{row['sig_true']}) N={row['N']}: Bug sig={row['kamann_bug_sig'][0]:.1f} ({row['sig_bias_pct_bug']:+.1f}%), Exact sig={row['exact_sig'][0]:.1f} ({row['sig_bias_pct_exact']:+.1f}%)")
    print("2. Real rMS (19<F438W<20, 0.4<Delta<1.0):")
    for cl, d in audit["real_rms"].items():
        for tag, r in d.items():
            print(f"   {cl} [{tag}, N={r['N']}]: Bug=({r['kamann_bug_uncens']['mu'][0]:.1f}, sig={r['kamann_bug_uncens']['sig'][0]:.1f}) | Exact_unc=({r['exact_uncens']['mu'][0]:.1f}, sig={r['exact_uncens']['sig'][0]:.1f}) | Exact_c30=({r['exact_cens30']['mu'][0]:.1f}, sig={r['exact_cens30']['sig'][0]:.1f}) | 2G vs 1G dBIC={r['rMS_2Gauss_vs_1Gauss']['dBIC_1_minus_2']:+.1f}")
    print("3. Full-MS 19<F438W<20 Model Comparison:")
    for cl in ["ngc1866", "ngc1856"]:
        r = full_results["clusters"][cl]["full_ms_19_20"]
        print(f"   {cl} (N={r['N']}, M~{r['med_mass_Msun']:.2f}): dBIC(M1-M3)={r['dBIC_M1_minus_M3']:+.1f}, dBIC(M2-M3)={r['dBIC_M2_minus_M3']:+.1f}, dWAIC(M2-M3)={r['dWAIC_M2_minus_M3']:+.1f}, lnB(M3/M1)={r['lnB_M3_over_M1']:+.1f}, lnB(M3/M2)={r['lnB_M3_over_M2']:+.1f}")
        print(f"     M3 med [w1,mu1,s1,mu2,s2]={[round(x,2) for x in r['M3_2Gauss']['median']]} | f_slow={r['M3_2Gauss']['f_slow_lt100'][0]:.2f}, f_inter={r['M3_2Gauss']['f_inter_100_220'][0]:.2f}, f_fast={r['M3_2Gauss']['f_fast_gt220'][0]:.2f}")
        print(f"     M4 spline modes={r['M4_Spline']['modes_Veq']} | f_slow={r['M4_Spline']['f_slow_lt100'][0]:.2f}, f_inter={r['M4_Spline']['f_inter_100_220'][0]:.2f}, f_fast={r['M4_Spline']['f_fast_gt220'][0]:.2f}")
    print("4. Mass Dependence (Full-MS M3 + Be-corrected):")
    for cl in ["ngc1866", "ngc1856"]:
        print(f"   {cl}:")
        for mb in full_results["clusters"][cl]["mass_bins"]:
            f3 = mb["fit"]["M3_2Gauss"]
            s_be = ""
            if "fit_incl_Be" in mb:
                fb = mb["fit_incl_Be"]
                s_be = f" | inclBe: <V>={fb['mean_Veq'][0]:.0f}, f_fast={fb['f_fast_gt220'][0]:.2f}"
            print(f"     F438W={mb['F438W_bin']} M~{mb['M_med_Msun']:.2f} (N={mb['N_clean']}, Be={mb['N_Be']}): <Veq>={f3['mean_Veq'][0]:.0f} [{f3['mean_Veq'][1]:.0f},{f3['mean_Veq'][2]:.0f}], f_slow={f3['f_slow_lt100'][0]:.2f}, f_inter={f3['f_inter_100_220'][0]:.2f}, f_fast={f3['f_fast_gt220'][0]:.2f}{s_be}")
    print("5. Colour Slices (19<F438W<20):")
    for cl in ["ngc1866", "ngc1856"]:
        print(f"   {cl}:")
        for cs in full_results["clusters"][cl]["colour_slices_19_20"]:
            print(f"     {cs['name']:20s} N={cs['N']:3d}: <Veq>={cs['M3_mean_Veq'][0]:5.1f} [{cs['M3_mean_Veq'][1]:5.1f},{cs['M3_mean_Veq'][2]:5.1f}], f_slow={cs['M3_f_slow'][0]:.2f}, f_inter={cs['M3_f_inter'][0]:.2f}, f_fast={cs['M3_f_fast'][0]:.2f}")
    print("6. Radial Bins (19<F438W<21):")
    for cl in ["ngc1866", "ngc1856"]:
        print(f"   {cl}:")
        for rb in full_results["clusters"][cl]["radial_bins_19_21"]:
            print(f"     {rb['bin']:12s} (r_med={rb['r_med_arcsec']:4.1f}\", N={rb['N']:3d}): <Veq>={rb['M3_mean_Veq'][0]:5.1f} [{rb['M3_mean_Veq'][1]:5.1f},{rb['M3_mean_Veq'][2]:5.1f}], f_slow={rb['M3_f_slow'][0]:.2f}, f_fast={rb['M3_f_fast'][0]:.2f}, f_bMS={rb['obs_frac_bMS_lt04']:.2f}")
    print("7. Mock-Injection Recovery:")
    for mk in full_results["convergence_and_mocks"]["mock_injection_recovery"]:
        print(f"   {mk['label']:26s}: true(s,i,f)=({mk['true_f_slow']:.2f},{mk['true_f_inter']:.2f},{mk['true_f_fast']:.2f}) -> M3=({mk['rec_M3_f_slow']:.2f},{mk['rec_M3_f_inter']:.2f},{mk['rec_M3_f_fast']:.2f}), dBIC(M2-M3)={mk['dBIC_M2_M3']:+.1f}, lnB(M3/M2)={mk['lnB_M3_M2']:+.1f}")


if __name__ == "__main__":
    main()
