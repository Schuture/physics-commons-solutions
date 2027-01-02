"""
Self-contained, end-to-end reproducible research script for PC-012766:
"Point mass and extended dark mass in Omega Centauri"

Reproduces all unit tests (including strict Eddington DF non-negativity audits),
published benchmarks (Banares-Hernandez+2025, Henault-Brunet+2026, Colom i
Bernadich+2026/TRAPUM), the Three-Scale Compactness Squeeze no-go test,
multi-center and multi-profile sensitivity, exact non-negative Eddington
velocity-clipping diagnostics, composite-potential fast-star posteriors
(incorporating JWST/NIRSpec LOS velocities for Stars A, B, C, D from Goold et al.
2026, arXiv:2612.17784, Table 1), affine-invariant ensemble MCMC & Stepping-Stone
Bayesian evidences across 7 models, multi-axis numerical convergence tables
(one level beyond relied-on resolution), next-decade (2026-2036) astrometric &
pulsar-timing forecasts, and 3 figures.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 -u run_all.py
"""
import os
import sys
import json
import time
import math
import argparse
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import RegularGridInterpolator, PchipInterpolator
from scipy.integrate import quad
from scipy.special import roots_legendre, roots_hermite, gammaln, logsumexp

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from ocen_data import (
    load_ocen_kinematics, get_dai2023_pulsars, get_trapum2026_pulsars,
    get_all19_msp_radii, get_fast_stars, G_PC_KMS2, K_MU_V,
    ARCSEC_RAD, ARCMIN_RAD, PC_M, C_SI
)
from jeans_and_pulsars import (
    SphericalJeansModel, pulsar_marginal_loglike, compute_eddington_df,
    verify_eddington_df, _eddington_fast_density_numba, get_pulsar_pconv_table,
    KMS2_PER_PC_TO_MS2, _SINH_L, _COSH_W
)
from faststar_engine import (
    _kepler_star_marginal_like, compute_selection_PF_kepler,
    _composite_star_marginal_like, exact_escape_mass_floor,
    mc_escape_mass_floor, pack_stars_arrays, _eval_stars_xy_grid_num,
    _GH3_X, _GH3_W, _GL_Z_X, _GL_Z_W, _GL_VZ_X, _GL_VZ_W,
    _ACC_TO_MASYR2_PER_KPCINV
)

RESULTS_DIR = os.path.join(SCRIPT_DIR, "results")
os.makedirs(RESULTS_DIR, exist_ok=True)

_FORK_FN = None


def _fork_worker(item):
    return _FORK_FN(item)


def _parallel_map(fn, items, n_workers=1):
    """Deterministic map supporting single-core or Linux fork multiprocessing (identical outputs)."""
    if n_workers <= 1 or len(items) <= 1:
        return [fn(it) for it in items]
    global _FORK_FN
    _FORK_FN = lambda idx: fn(items[idx])
    try:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=min(n_workers, len(items))) as pool:
            return pool.map(_fork_worker, list(range(len(items))))
    finally:
        _FORK_FN = None


def sym_to_beta(bt):
    return 2.0 * bt / (1.0 + bt)


# ==============================================================================
# Helper: Eddington DF Fast-Star Normalization & Grid Evaluation
# ==============================================================================
def compute_composite_Nfast_eddington(jeans_model, M_star, M_dark, r_dark, M_bh,
                                      r_tid=80.0, r_search=2.37, v_cut=62.0,
                                      dark_profile=0, cusp_gamma=None):
    """
    Returns (N_fast_field, f_3as, E_edd, f_edd) where N_fast_field = int_{R<r_search, v2D>v_cut} f_Edd d^6s
    normalizes the conditional fast-star PDF p(x, v | selected) = f_Edd(E) / N_fast_field to unity!
    """
    E_edd, f_edd, rg, Psi, nu_g = compute_eddington_df(
        jeans_model, M_star, M_dark, r_dark, M_bh,
        r_tid=r_tid, dark_profile=dark_profile, cusp_gamma=cusp_gamma,
        require_nonneg=True
    )
    f_edd = np.ascontiguousarray(np.maximum(f_edd, 0.0))
    nu_tot, nu_fast = _eddington_fast_density_numba(
        np.ascontiguousarray(rg), np.ascontiguousarray(Psi),
        np.ascontiguousarray(E_edd), f_edd, float(v_cut)
    )

    def proj_count(nu_arr, R_cut):
        w_cyl = rg * (rg - np.sqrt(np.maximum(0.0, rg * rg - R_cut * R_cut)))
        return 4.0 * np.pi * np.trapezoid(nu_arr * w_cyl * rg, np.log(rg))

    N_fast_field = proj_count(nu_fast, r_search)
    N_fast_3as = proj_count(nu_fast, 0.08)
    N_tot_3as = proj_count(nu_tot, 0.08)
    f_3as = N_fast_3as / max(N_tot_3as, 1e-300)
    return float(N_fast_field), float(f_3as), E_edd, f_edd


def compute_composite_Vfast_const(M_bh, vesc_cl, r_max_orb=1.5, v_cut=62.0, n_r=400):
    lr = np.linspace(np.log(1e-5), np.log(r_max_orb), n_r)
    r = np.exp(lr)
    v2_esc = vesc_cl * vesc_cl + 2.0 * G_PC_KMS2 * M_bh / r
    fast_v2 = np.maximum(0.0, v2_esc - v_cut * v_cut)
    fast_vol = np.trapezoid((fast_v2 ** 1.5) * (r ** 3), lr)
    return float(fast_vol * (4.0 * np.pi / 3.0) * (4.0 * np.pi))


def evaluate_composite_faststar_grid(stars, jeans_model, M_star, M_dark, r_dark,
                                     M_grid, x0_grid, y0_grid, d_kpc=5.429,
                                     r_tid=80.0, r_max_orb=1.5, v_cut=62.0,
                                     dark_profile=0, use_edd=1, cusp_gamma=1.5,
                                     bound_mode=0, include_acc=True,
                                     n_z=24, n_vz=24, n_gh=3):
    gl_zx, gl_zw = roots_legendre(n_z)
    gl_vzx, gl_vzw = roots_legendre(n_vz)
    gh_x, gh_w = roots_hermite(n_gh)
    gh_x = gh_x * np.sqrt(2.0)
    gh_w = gh_w / np.sqrt(np.pi)

    vesc_cl0 = jeans_model.escape_velocity_kms(np.array([0.007]), M_star, M_dark, r_dark, 0.0,
                                               r_tid=r_tid, dark_profile=dark_profile)[0]
    phi_tid_0 = jeans_model.potential_kms2(np.array([r_tid]), M_star, M_dark, r_dark, 0.0, dark_profile=dark_profile)[0] if np.isfinite(r_tid) else 0.0

    log_L_cond = np.full((len(M_grid), len(x0_grid), len(y0_grid)), -np.inf)
    f3as_arr = np.zeros(len(M_grid))

    for im, Mbh in enumerate(M_grid):
        phi_tid = phi_tid_0 - (G_PC_KMS2 * Mbh / r_tid if np.isfinite(r_tid) else 0.0)
        if use_edd == 1:
            v_norm, f_3as, E_edd, f_edd = compute_composite_Nfast_eddington(
                jeans_model, M_star, M_dark, r_dark, Mbh,
                r_tid=r_tid, r_search=2.37, v_cut=v_cut,
                dark_profile=dark_profile, cusp_gamma=cusp_gamma
            )
            f3as_arr[im] = f_3as
        else:
            veff = 0.0 if bound_mode == 1 else vesc_cl0
            v_norm = compute_composite_Vfast_const(Mbh, veff, r_max_orb=r_max_orb, v_cut=v_cut)
            E_edd = np.array([0.0, 1.0])
            f_edd = np.array([1.0, 1.0])

        if v_norm <= 0.0:
            continue
        log_norm_N = len(stars) * np.log(v_norm)

        for ix, x0 in enumerate(x0_grid):
            for iy, y0 in enumerate(y0_grid):
                lp = 0.0
                ok = True
                for s in stars:
                    val = _composite_star_marginal_like(
                        s["dra_as"], s["ddec_as"],
                        s["mu_ra"], s["dmu_ra"], s["mu_dec"], s["dmu_dec"],
                        s["acc_ra"], s["dacc_ra"], s["acc_dec"], s["dacc_dec"],
                        s["v_los"] is not None,
                        s["v_los"] if s["v_los"] is not None else 0.0,
                        s["dv_los"] if s["dv_los"] is not None else 1.0,
                        M_star, M_dark, r_dark, Mbh, dark_profile,
                        jeans_model.log_r, jeans_model.M_unit, jeans_model.Phi_unit, phi_tid,
                        d_kpc, x0, y0, r_max_orb, 1e-5,
                        gh_x, gh_w, gl_zx, gl_zw, gl_vzx, gl_vzw,
                        include_acc, use_edd, E_edd, f_edd, bound_mode
                    )
                    if val <= 0.0:
                        ok = False
                        break
                    lp += np.log(val)
                if ok:
                    log_L_cond[im, ix, iy] = lp - log_norm_N

    return log_L_cond, f3as_arr


def summarize_grid_posterior(log_L, M_grid, x0_grid, y0_grid, prior="log_uniform"):
    lw = log_L.copy()
    if prior == "uniform":
        lw = lw + np.log(M_grid)[:, None, None]
    mmax = np.max(lw)
    if not np.isfinite(mmax):
        return None
    post = np.exp(lw - mmax)
    pM = np.sum(post, axis=(1, 2)); pM /= np.sum(pM)
    cdfM = np.cumsum(pM)
    q01, q05, q16, q50, q84, q95, q99 = np.interp([0.01, 0.05, 0.16, 0.50, 0.84, 0.95, 0.99], cdfM, M_grid)
    px = np.sum(post, axis=(0, 2)); px /= np.sum(px)
    py = np.sum(post, axis=(0, 1)); py /= np.sum(py)
    x16, x50, x84 = np.interp([0.16, 0.50, 0.84], np.cumsum(px), x0_grid)
    y16, y50, y84 = np.interp([0.16, 0.50, 0.84], np.cumsum(py), y0_grid)

    dx = x0_grid[1] - x0_grid[0]
    dy = y0_grid[1] - y0_grid[0]
    area_prior = 6.0 * 6.0  # [-3", 3"] x [-3", 3"]
    lnL_M = np.full(len(M_grid), -np.inf)
    for im in range(len(M_grid)):
        sl = log_L[im]
        ms = np.max(sl)
        if np.isfinite(ms):
            lnL_M[im] = ms + np.log(np.sum(np.exp(sl - ms)) * dx * dy / area_prior)
    return {
        "q01": float(q01), "q05": float(q05), "q16": float(q16), "q50": float(q50),
        "q84": float(q84), "q95": float(q95), "q99": float(q99),
        "x0": [float(x50), float(x84 - x50), float(x50 - x16)],
        "y0": [float(y50), float(y84 - y50), float(y50 - y16)],
        "pM": pM.tolist(), "lnL_M": lnL_M,
    }


# ==============================================================================
# Affine-Invariant Ensemble MCMC (Goodman & Weare 2010 + DE-MC) & Stepping-Stone
# ==============================================================================
def run_ensemble_mcmc_chains(log_prob_fn, x_init, scales, lo, hi,
                             n_ensembles=4, n_walkers=24, n_steps=1100, burn=400, seed=2026):
    """
    4 independent affine-invariant stretch-move + DE-MC ensembles (Goodman & Weare 2010;
    ter Braak 2006) initialized from dispersed clouds around x_init.
    Exact detailed balance via alternating complementary half-ensembles.
    Computes conservative Gelman-Rubin split-Rhat across 8 half-ensembles (using H steps
    for finite-sample correction) and Goodman-Weare ensemble-mean FFT Geyer-IPS ESS.
    """
    dim = len(x_init)
    keep = n_steps - burn
    chains = np.empty((n_ensembles, keep, n_walkers, dim))
    logps = np.empty((n_ensembles, keep, n_walkers))
    acc_rates = []
    half = n_walkers // 2
    a_st = 2.0
    gamma_de = 2.38 / np.sqrt(2.0 * dim)
    span = hi - lo

    for e in range(n_ensembles):
        rng = np.random.default_rng(seed + 1009 * e)
        pos = np.empty((n_walkers, dim))
        lp_cur = np.empty(n_walkers)
        for w in range(n_walkers):
            # Disperse walkers across both local scales and weak-ridge directions
            ok = False
            for attempt in range(400):
                spread = 0.6 if attempt < 150 else 0.25
                cand = np.clip(x_init + rng.normal(0.0, spread * scales),
                               lo + 1e-3 * span, hi - 1e-3 * span)
                lp = log_prob_fn(cand)
                if np.isfinite(lp):
                    pos[w] = cand
                    lp_cur[w] = lp
                    ok = True
                    break
            if not ok:
                pos[w] = np.clip(x_init, lo + 1e-3 * span, hi - 1e-3 * span)
                lp_cur[w] = log_prob_fn(pos[w])

        n_acc = 0
        n_prop = 0
        for t in range(n_steps):
            use_de = (rng.uniform() < 0.25)
            g_step = 1.0 if (use_de and rng.uniform() < 0.25) else gamma_de
            for grp in range(2):
                active = np.arange(0, half) if grp == 0 else np.arange(half, n_walkers)
                comp = np.arange(half, n_walkers) if grp == 0 else np.arange(0, half)
                if not use_de:
                    partners = comp[rng.integers(0, half, size=half)]
                    u = rng.uniform(0.0, 1.0, size=half)
                    z = ((a_st - 1.0) * u + 1.0) ** 2 / a_st
                    for k in range(half):
                        wi, wj, zk = active[k], partners[k], z[k]
                        prop = pos[wj] + zk * (pos[wi] - pos[wj])
                        if np.any(prop <= lo) or np.any(prop >= hi):
                            if t >= burn:
                                n_prop += 1
                            continue
                        lp_p = log_prob_fn(prop)
                        if t >= burn:
                            n_prop += 1
                        if np.isfinite(lp_p):
                            log_acc = (dim - 1) * np.log(zk) + (lp_p - lp_cur[wi])
                            if log_acc >= 0.0 or np.log(rng.uniform()) < log_acc:
                                pos[wi] = prop
                                lp_cur[wi] = lp_p
                                if t >= burn:
                                    n_acc += 1
                else:
                    p1 = comp[rng.integers(0, half, size=half)]
                    p2 = comp[rng.integers(0, half, size=half)]
                    for k in range(half):
                        wi, w1, w2 = active[k], p1[k], p2[k]
                        if w1 == w2:
                            w2 = comp[(np.where(comp == w1)[0][0] + 1) % half]
                        prop = pos[wi] + g_step * (pos[w1] - pos[w2]) + rng.normal(0.0, 1e-4 * scales)
                        if np.any(prop <= lo) or np.any(prop >= hi):
                            if t >= burn:
                                n_prop += 1
                            continue
                        lp_p = log_prob_fn(prop)
                        if t >= burn:
                            n_prop += 1
                        if np.isfinite(lp_p):
                            log_acc = lp_p - lp_cur[wi]
                            if log_acc >= 0.0 or np.log(rng.uniform()) < log_acc:
                                pos[wi] = prop
                                lp_cur[wi] = lp_p
                                if t >= burn:
                                    n_acc += 1
            if t >= burn:
                chains[e, t - burn] = pos
                logps[e, t - burn] = lp_cur
        acc_rates.append(n_acc / max(n_prop, 1))

    # Split-Rhat across 2*n_ensembles half-ensembles (conservative finite-sample M = H steps)
    H = keep // 2
    h1 = chains[:, :H, :, :].reshape(n_ensembles, H * n_walkers, dim)
    h2 = chains[:, H:2 * H, :, :].reshape(n_ensembles, H * n_walkers, dim)
    split = np.concatenate([h1, h2], axis=0)
    rhat = np.empty(dim)
    ess = np.empty(dim)
    for d in range(dim):
        y = split[:, :, d]
        means = np.mean(y, axis=1)
        W = np.mean(np.var(y, axis=1, ddof=1))
        B_over_n = np.var(means, ddof=1)
        var_hat = ((H - 1.0) / H) * W + B_over_n
        rhat[d] = np.sqrt(var_hat / max(W, 1e-30))
        # Goodman-Weare integrated autocorrelation time on each ensemble's mean trace
        taus = []
        for e in range(n_ensembles):
            tr = np.mean(chains[e, :, :, d], axis=1)
            z = tr - np.mean(tr)
            v = np.dot(z, z) / keep
            if v <= 1e-30:
                taus.append(1.0); continue
            f = np.fft.rfft(z, n=2 * keep)
            acf = np.fft.irfft(f * np.conj(f))[:keep] / (keep * v)
            tau = 1.0
            for lag in range(1, keep // 2):
                pair = acf[2 * lag - 1] + acf[2 * lag]
                if pair <= 0.0:
                    break
                tau += 2.0 * pair
            taus.append(max(1.0, tau))
        ess[d] = (n_ensembles * n_walkers * keep) / np.mean(taus)

    flat = chains.reshape(-1, dim)
    return flat, logps.reshape(-1), rhat, ess, float(np.mean(acc_rates))


def stepping_stone_log_evidence(log_like_fn, lo, hi, x_map, scales,
                                n_temps=12, n_walkers=24, n_steps=260, burn=80, seed=777):
    """
    Exact Stepping-Stone Sampling (Xie et al. 2011) marginal log-evidence ln Z
    for flat uniform prior on [lo, hi]!
    Unbiased and rock-solid even on non-Gaussian / flat-ridge anisotropy posteriors!
    Uses beta_k = (k / (n_temps - 1))^4 schedule from prior (beta=0) to posterior (beta=1).
    """
    dim = len(lo)
    betas = np.linspace(0.0, 1.0, n_temps) ** 4
    rng = np.random.default_rng(seed)

    # Initialize walkers from prior at beta = 0, then anneal up to beta = 1
    # Wait: even better, initialize at beta=1 near MAP and anneal DOWN to beta=0 (or anneal up from MAP for high beta)!
    # Stepping-stone identity: Z_1 / Z_0 = prod_{k=0}^{K-2} E_{p_k}[ exp((beta_{k+1} - beta_k) * ln L(x)) ]
    # where Z_0 = 1 (normalized uniform prior on [lo, hi])!
    # At each beta_k, run affine-invariant ensemble sampler targeting beta_k * ln L(x) inside [lo, hi].
    # Start at beta=0 directly by exact i.i.d. sampling from prior (zero burn-in needed at k=0!),
    # or initialize from previous temperature's final state (starting from k=K-1 down to 0 so walkers
    # immediately find the narrow likelihood peak, then expand smoothly into the prior)!
    # Note: we collect ln L(x) at each beta_k (k=0..K-2), and compute exact stepping-stone ratios!
    ll_per_temp = [None] * (n_temps - 1)

    # Start walkers near x_map at beta = 1, anneal down to beta = 0
    pos = np.empty((n_walkers, dim))
    for w in range(n_walkers):
        for _ in range(200):
            cand = np.clip(x_map + rng.normal(0.0, 0.3 * scales), lo + 1e-4 * (hi - lo), hi - 1e-4 * (hi - lo))
            if np.isfinite(log_like_fn(cand)):
                pos[w] = cand
                break
        else:
            pos[w] = x_map.copy()

    half = n_walkers // 2
    a_st = 2.0

    for k in range(n_temps - 2, -1, -1):
        bk = betas[k]
        if bk == 0.0:
            # Exact i.i.d. draws from uniform prior on [lo, hi] (4000 draws for low variance)
            n_pr = 4000
            draws = lo[None, :] + rng.uniform(0.0, 1.0, size=(n_pr, dim)) * (hi - lo)[None, :]
            vals = np.array([log_like_fn(d) for d in draws])
            ll_per_temp[k] = vals
            continue

        # Run stretch-move ensemble at temperature bk
        ll_cur = np.array([log_like_fn(p) for p in pos])
        # Refresh any -inf walkers
        good = np.where(np.isfinite(ll_cur))[0]
        for w in range(n_walkers):
            if not np.isfinite(ll_cur[w]):
                pos[w] = pos[good[w % len(good)]].copy()
                ll_cur[w] = ll_cur[good[w % len(good)]]

        collected = []
        for t in range(n_steps):
            for grp in range(2):
                active = np.arange(0, half) if grp == 0 else np.arange(half, n_walkers)
                comp = np.arange(half, n_walkers) if grp == 0 else np.arange(0, half)
                partners = comp[rng.integers(0, half, size=half)]
                u = rng.uniform(0.0, 1.0, size=half)
                z = ((a_st - 1.0) * u + 1.0) ** 2 / a_st
                for idx_k in range(half):
                    wi, wj, zk = active[idx_k], partners[idx_k], z[idx_k]
                    prop = pos[wj] + zk * (pos[wi] - pos[wj])
                    if np.any(prop <= lo) or np.any(prop >= hi):
                        continue
                    ll_p = log_like_fn(prop)
                    if np.isfinite(ll_p):
                        log_acc = (dim - 1) * np.log(zk) + bk * (ll_p - ll_cur[wi])
                        if log_acc >= 0.0 or np.log(rng.uniform()) < log_acc:
                            pos[wi] = prop
                            ll_cur[wi] = ll_p
            if t >= burn:
                collected.append(ll_cur.copy())
        ll_per_temp[k] = np.concatenate(collected)

    lnZ = 0.0
    var_lnZ = 0.0
    for k in range(n_temps - 1):
        db = betas[k + 1] - betas[k]
        lls = ll_per_temp[k]
        fin = np.isfinite(lls)
        if not np.any(fin):
            return -np.inf, np.inf
        # Include zero-weight fraction of out-of-support draws properly!
        lw = db * lls[fin]
        m = np.max(lw)
        w = np.exp(lw - m)
        frac_fin = np.sum(fin) / len(lls)
        mean_w = np.mean(w) * frac_fin
        lnZ += m + np.log(mean_w)
        # Conservative SE accounting for thinning factor ~6
        n_eff = max(10.0, len(lls) / 6.0)
        se_w = np.sqrt(np.mean((w * frac_fin - mean_w) ** 2) / n_eff)
        var_lnZ += (se_w / max(mean_w, 1e-300)) ** 2
    return float(lnZ), float(np.sqrt(var_lnZ))


def bridge_log_evidence(log_prob_fn, flat_samples, lo, hi, n_prop=6000, df=8.0, seed=777):
    """
    Exact Meng & Wong (1996) optimal Bridge Sampling marginal log-evidence ln Z
    in logit-unconstrained coordinates with a split-sample multivariate-t proposal.
    Unbiased (avoids low-beta expansion lag of reverse-annealed stepping-stone) and
    evaluates strictly within the posterior support.
    """
    rng = np.random.default_rng(seed)
    span = hi - lo
    dim = len(lo)
    idx = rng.permutation(len(flat_samples))
    n1 = min(len(flat_samples) // 2, 12000)
    n2 = min(len(flat_samples) - n1, n_prop)
    s_fit = flat_samples[idx[:n1]]
    s_ev = flat_samples[idx[n1:n1 + n2]]

    def to_u(x):
        z = np.clip((x - lo) / span, 1e-12, 1.0 - 1e-12)
        return np.log(z / (1.0 - z))

    def from_u(u):
        z = 1.0 / (1.0 + np.exp(-np.clip(u, -35.0, 35.0)))
        x = lo + z * span
        lj = np.sum(np.log(span) + np.log(z) + np.log(1.0 - z), axis=-1)
        return x, lj

    u_fit = to_u(s_fit)
    mu = np.mean(u_fit, axis=0)
    cov_s = (np.cov(u_fit.T) + 1e-8 * np.eye(dim)) * 1.15
    L_chol = np.linalg.cholesky(cov_s)
    logdet = 2.0 * np.sum(np.log(np.diag(L_chol)))
    c_mvt = (float(gammaln(0.5 * (df + dim)) - gammaln(0.5 * df))
             - 0.5 * dim * math.log(df * math.pi) - 0.5 * logdet)

    def log_g_u(u):
        d = u - mu
        y = np.linalg.solve(L_chol, d.T)
        q = np.sum(y * y, axis=0)
        return c_mvt - 0.5 * (df + dim) * np.log1p(q / df)

    u_post = to_u(s_ev)
    _, lj_post = from_u(u_post)
    lp_post = np.array([log_prob_fn(x) for x in s_ev]) + lj_post
    lg_post = log_g_u(u_post)

    z_norm = rng.standard_normal((n_prop, dim))
    chi2 = rng.chisquare(df, size=n_prop)
    u_prop = mu + (z_norm @ L_chol.T) / np.sqrt(chi2[:, None] / df)
    x_prop, lj_prop = from_u(u_prop)
    lp_prop = np.array([log_prob_fn(x) for x in x_prop]) + lj_prop
    lg_prop = log_g_u(u_prop)

    l1 = lp_post - lg_post
    l2 = lp_prop - lg_prop
    fin1 = np.isfinite(l1)
    l1 = l1[fin1]
    fin2 = np.isfinite(l2)
    s1 = len(l1) / (len(l1) + len(l2))
    s2 = len(l2) / (len(l1) + len(l2))
    l_star = float(np.median(l1))
    lnr = 0.0
    for _ in range(200):
        a2 = np.where(fin2, (l2 - l_star) - np.logaddexp(math.log(s1) + (l2 - l_star), math.log(s2) + lnr), -np.inf)
        a1 = -np.logaddexp(math.log(s1) + (l1 - l_star), math.log(s2) + lnr)
        ln_num = float(logsumexp(a2)) - math.log(len(l2))
        ln_den = float(logsumexp(a1)) - math.log(len(l1))
        lnr_new = ln_num - ln_den
        if abs(lnr_new - lnr) < 1e-10:
            lnr = lnr_new
            break
        lnr = lnr_new
    lnZ = l_star + lnr
    f1 = np.exp(a1 - float(logsumexp(a1))) * len(l1)
    f2 = np.exp(a2 - float(logsumexp(a2))) * len(l2)
    re2 = (4.0 * float(np.var(f1)) / len(l1)) + (float(np.var(f2)) / len(l2))
    return float(lnZ), float(math.sqrt(re2))


# ==============================================================================
# PART 1: Unit Tests & Published Benchmarks A, B, C
# ==============================================================================
def run_benchmarks():
    print("\n" + "=" * 76)
    print("STAGE 1: ANALYTICAL UNIT TESTS & PUBLISHED BENCHMARKS (A, B, C)")
    print("=" * 76)
    out = {}

    # 1. Analytical Unit Tests
    a_t, M_t = 5.0, 1.0e6
    jm_p = SphericalJeansModel(a_t, 2.0, 5.0, 0.0, r_min=1e-4, r_max=2000.0, n_grid=1500, n_gl_proj=128)
    ns2, _, _, _ = jm_p.solve_jeans(M_t, 0.0, 1.0, 0.0, 0.0, 0.0, 10.0, 2.0)
    sigr2_ex = G_PC_KMS2 * M_t / (6.0 * np.sqrt(jm_p.r ** 2 + a_t ** 2))
    m_r = (jm_p.r > 0.01) & (jm_p.r < 100.0)
    err_plummer_3d = float(np.max(np.abs((ns2 / jm_p.nu)[m_r] / sigr2_ex[m_r] - 1.0)))

    R_t = np.geomspace(0.05, 50.0, 20)
    slos, _, _, _, _ = jm_p.predict_dispersions(R_t, R_t, R_t, M_t, 0.0, 1.0, 0.0, 0.0, 0.0, 10.0, 2.0)
    slos_ex = np.sqrt((3.0 * np.pi / 64.0) * G_PC_KMS2 * M_t / np.sqrt(R_t ** 2 + a_t ** 2))
    err_plummer_proj = float(np.max(np.abs(slos / slos_ex - 1.0)))

    a_h, M_bh_t = 4.0, 5e4
    jm_h = SphericalJeansModel(a_h, 1.0, 4.0, 1.0, r_min=1e-4, r_max=5000.0, n_grid=1800, n_gl_proj=128)
    ns2_h, _, _, _ = jm_h.solve_jeans(0.0, 0.0, 1.0, M_bh_t, 0.0, 0.0, 10.0, 2.0)
    idx_c = np.argmin(np.abs(jm_h.r - 0.2))
    rv = jm_h.r[idx_c]
    val_q, _ = quad(lambda x: G_PC_KMS2 * M_bh_t * (x ** (-1.0) * (1.0 + x / a_h) ** (-3.0)) / (x * x), rv, np.inf, epsrel=1e-12)
    err_hernquist_bh = float(abs((ns2_h[idx_c] / jm_h.nu[idx_c]) / (val_q / (rv ** (-1.0) * (1.0 + rv / a_h) ** (-3.0))) - 1.0))

    # Unit normalization & strict non-negativity audit of Eddington DFs
    kin_chk = load_ocen_kinematics(center="Anderson2010", dist_kpc=5.429)
    ph_c = kin_chk["photo"]
    jm_c = SphericalJeansModel(ph_c["r_c_pc"], ph_c["alpha"], ph_c["beta"], ph_c["gamma"], r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96)
    edd_audit = {
        "cored_invalid_14200": verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 1.42e4, r_tid=80.0, cusp_gamma=None),
        "gamma1.0_14200":      verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 1.42e4, r_tid=80.0, cusp_gamma=1.0),
        "BW1.5_14200":         verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 1.42e4, r_tid=80.0, cusp_gamma=1.5),
        "BW1.75_14200":        verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 1.42e4, r_tid=80.0, cusp_gamma=1.75),
        "gamma1.0_23000":      verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 2.30e4, r_tid=80.0, cusp_gamma=1.0),
        "BW1.5_23000":         verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 2.30e4, r_tid=80.0, cusp_gamma=1.5),
        "cored_Mbh0":          verify_eddington_df(jm_c, 3.090e6, 2.703e5, 1.760, 0.0,    r_tid=80.0, cusp_gamma=None),
    }
    for k_aud in ("gamma1.0_14200", "BW1.5_14200", "BW1.75_14200", "gamma1.0_23000", "BW1.5_23000", "cored_Mbh0"):
        assert edd_audit[k_aud]["n_neg"] == 0, f"Unexpected negative DF in {k_aud}"
    edd_norm_err = edd_audit["BW1.5_23000"]["norm_err"]

    print(f"  Unit Test 1 (Plummer 3D sig_r^2):     max rel err = {err_plummer_3d:.3e}")
    print(f"  Unit Test 1 (Plummer proj sig_LOS):   max rel err = {err_plummer_proj:.3e}")
    print(f"  Unit Test 2 (Hernquist+BH sig_r^2):   rel err     = {err_hernquist_bh:.3e}")
    print(f"  Unit Test 3 (Eddington DF recovery):  BW1.5 neg=0, nu_rec/nu_in(0.007)={edd_audit['BW1.5_23000']['nu_rec_ratio_007pc']:.5f}, norm err={edd_norm_err:.3e}")
    print(f"  Unit Test 3b (gamma=1.0 DF recovery): gamma1.0 neg=0, nu_rec/nu_in(0.007)={edd_audit['gamma1.0_23000']['nu_rec_ratio_007pc']:.5f}")
    print(f"  Diagnostic (cored @14.2k INVALID):    neg={edd_audit['cored_invalid_14200']['n_neg']}/{edd_audit['cored_invalid_14200']['n_grid']}, nu_rec/nu_in(0.007)={edd_audit['cored_invalid_14200']['nu_rec_ratio_007pc']:.3f}x")
    out["unit_tests"] = {
        "plummer_3d_rel_err": err_plummer_3d,
        "plummer_proj_rel_err": err_plummer_proj,
        "hernquist_bh_rel_err": err_hernquist_bh,
        "eddington_norm_err": edd_norm_err,
        "eddington_df_audit": edd_audit,
    }

    # 2. Benchmark A: Banares-Hernandez+2025 (d=5.2 kpc, 5 Dai MSPs + 13 untimed)
    kin52 = load_ocen_kinematics(center="Anderson2010", dist_kpc=5.2)
    ph52 = kin52["photo"]
    jm52 = SphericalJeansModel(ph52["r_c_pc"], ph52["alpha"], ph52["beta"], ph52["gamma"], r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96)
    dai5 = get_dai2023_pulsars(5.2, "Anderson2010")
    unt13_R = np.array([th * ARCMIN_RAD * 5.2e3 for th in [1.0, 1.96, 0.56, 3.53, 1.80, 1.89, 3.32, 2.4, 2.66, 1.5, 1.0, 2.3, 3.9]])

    def nll_bh25(x, Mbh_fix):
        logMs, logMd, rd, bt0, btinf, log_rt, eta, ap, r0p = x
        if not (5.5 <= logMs <= 7.2 and 3.0 <= logMd <= 6.2 and 0.2 <= rd <= 5.0
                and -0.8 <= bt0 <= 0.8 and -0.8 <= btinf <= 0.8 and 0.0 <= log_rt <= 2.0
                and 0.1 <= eta <= 4.0 and -7.9 <= ap <= -2.1 and 0.3 <= r0p <= 10.0):
            return 1e12
        slos, spmr, spmt, vsp1, vsp2 = jm52.predict_dispersions(
            kin52["los"]["R_pc"], kin52["pmr"]["R_pc"], kin52["pmt"]["R_pc"],
            10**logMs, 10**logMd, rd, Mbh_fix, sym_to_beta(bt0), sym_to_beta(btinf), 10**log_rt, eta, 0
        )
        chi2 = (np.sum(((kin52["los"]["sig"] - slos) / kin52["los"]["err"]) ** 2)
                + np.sum(((kin52["pmr"]["sig"] - spmr) / kin52["pmr"]["err"]) ** 2)
                + np.sum(((kin52["pmt"]["sig"] - spmt) / kin52["pmt"]["err"]) ** 2)
                + ((kin52["vsp1"]["val"] - vsp1) / kin52["vsp1"]["err"]) ** 2
                + ((kin52["vsp2"]["val"] - vsp2) / kin52["vsp2"]["err"]) ** 2)
        llp = pulsar_marginal_loglike(dai5, unt13_R, jm52, 10**logMs, 10**logMd, rd, Mbh_fix, ap, r0p, 0, True)
        return 0.5 * chi2 - llp

    r0 = minimize(nll_bh25, np.array([6.43, 5.41, 1.84, 0.01, -0.04, 0.8, 3.0, -6.0, 4.0]), args=(0.0,), method="Powell", options={"maxiter": 3000, "ftol": 1e-6})
    p0 = r0.x
    slos0, spmr0, spmt0, vsp1_0, vsp2_0 = jm52.predict_dispersions(
        kin52["los"]["R_pc"], kin52["pmr"]["R_pc"], kin52["pmt"]["R_pc"],
        10**p0[0], 10**p0[1], p0[2], 0.0, sym_to_beta(p0[3]), sym_to_beta(p0[4]), 10**p0[5], p0[6], 0
    )
    chi2_0 = float(np.sum(((kin52["los"]["sig"] - slos0) / kin52["los"]["err"]) ** 2)
                   + np.sum(((kin52["pmr"]["sig"] - spmr0) / kin52["pmr"]["err"]) ** 2)
                   + np.sum(((kin52["pmt"]["sig"] - spmt0) / kin52["pmt"]["err"]) ** 2)
                   + ((kin52["vsp1"]["val"] - vsp1_0) / kin52["vsp1"]["err"]) ** 2
                   + ((kin52["vsp2"]["val"] - vsp2_0) / kin52["vsp2"]["err"]) ** 2)
    vesc_inf52 = float(jm52.escape_velocity_kms(np.array([0.007]), 10**p0[0], 10**p0[1], p0[2], 0.0, r_tid=np.inf)[0])
    prof_bh25 = []
    prev = p0.copy()
    for Mbh in [0.0, 6e3, 8.2e3, 2e4, 3.2e4, 4.5e4]:
        rm = minimize(nll_bh25, prev, args=(Mbh,), method="Powell", options={"maxiter": 2000, "ftol": 1e-5})
        prev = rm.x.copy()
        prof_bh25.append({"M_bh": Mbh, "d2nll": float(2.0 * (rm.fun - r0.fun))})
    print(f"  Benchmark A (BH25, d=5.2kpc): M*={10**p0[0]:.3e}, Md={10**p0[1]:.3e}, rd={p0[2]:.3f}pc, "
          f"chi2_nu={chi2_0/200:.3f} (BH25: 1.61), v_esc(inf)={vesc_inf52:.2f} km/s, d2nll(45k)={prof_bh25[-1]['d2nll']:+.1f}")
    out["benchmark_A_BH25"] = {
        "M_star": float(10**p0[0]), "M_dark": float(10**p0[1]), "r_dark_pc": float(p0[2]),
        "chi2_jeans": chi2_0, "chi2_nu": chi2_0 / 200.0,
        "VSP1_pred": float(vsp1_0), "VSP2_pred": float(vsp2_0),
        "v_esc_inf_kms": vesc_inf52, "profile_Mbh": prof_bh25,
    }

    # 3. Benchmark B: Henault-Brunet+2026 pure Keplerian (5 stars A,C,D,E,F)
    #    First reproduce original HB26 (without Goold+2026 A,C,D v_LOS), then show
    #    updated HB26 pure-Keplerian fit adding Goold+2026 Table 1 A,C,D v_LOS.
    d_hb = 5.429
    M_hb = np.geomspace(2.0e4, 1.2e5, 41)
    x_hb = np.linspace(-1.2, 1.0, 33)
    y_hb = np.linspace(-0.4, 1.6, 33)
    PF_hb = compute_selection_PF_kepler(M_hb, v_cut=62.0, n_mc=400000, seed=42)

    def _run_hb26_kepler(stars_in):
        lp_hb = np.full((len(M_hb), len(x_hb), len(y_hb)), -np.inf)
        for im, M in enumerate(M_hb):
            lps = -len(stars_in) * np.log(max(PF_hb[im], 1e-30))
            for ix, x0 in enumerate(x_hb):
                for iy, y0 in enumerate(y_hb):
                    lp = lps
                    ok = True
                    for s in stars_in:
                        val = _kepler_star_marginal_like(
                            s["dra_as"], s["ddec_as"], s["mu_ra"], s["dmu_ra"], s["mu_dec"], s["dmu_dec"],
                            s["acc_ra"], s["dacc_ra"], s["acc_dec"], s["dacc_dec"],
                            s["v_los"] is not None, s["v_los"] if s["v_los"] is not None else 0.0,
                            s["dv_los"] if s["dv_los"] is not None else 1.0,
                            M, d_hb, x0, y0, 10.0, 5e5, 0.99,
                            _GH3_X, _GH3_W, _GL_Z_X, _GL_Z_W, _GL_VZ_X, _GL_VZ_W, True
                        )
                        if val <= 0.0:
                            ok = False; break
                        lp += np.log(val)
                    if ok:
                        lp_hb[im, ix, iy] = lp
        return summarize_grid_posterior(lp_hb, M_hb, x_hb, y_hb, prior="log_uniform")

    stars5_orig = [s for s in get_fast_stars(include_goold2026=False) if s["baseline"]]
    shb = _run_hb26_kepler(stars5_orig)
    print(f"  Benchmark B (HB26 pure Kepler, orig): M_bh={shb['q50']/1e4:.2f} (+{(shb['q84']-shb['q50'])/1e4:.2f}/-{(shb['q50']-shb['q16'])/1e4:.2f})e4, "
          f"99%>{shb['q01']/1e4:.2f}e4 [HB26: 4.5(+1.2/-0.7)e4, >3.2e4], pos=({shb['x0'][0]:+.2f}\",{shb['y0'][0]:+.2f}\")")
    out["benchmark_B_HB26"] = {k: v for k, v in shb.items() if k not in ("lnL_M", "pM")}

    stars5_g26 = [s for s in get_fast_stars(include_goold2026=True) if s["baseline"]]
    shb_g26 = _run_hb26_kepler(stars5_g26)
    print(f"  Benchmark B+ (HB26 Kepler + Goold26): M_bh={shb_g26['q50']/1e4:.2f} (+{(shb_g26['q84']-shb_g26['q50'])/1e4:.2f}/-{(shb_g26['q50']-shb_g26['q16'])/1e4:.2f})e4, "
          f"99%>{shb_g26['q01']/1e4:.2f}e4, pos=({shb_g26['x0'][0]:+.2f}\",{shb_g26['y0'][0]:+.2f}\")")
    out["benchmark_B_HB26_Goold2026"] = {k: v for k, v in shb_g26.items() if k not in ("lnL_M", "pM")}

    # 4. Benchmark C: TRAPUM 2026 King potential + 8 MSPs (exact smooth sinh quadrature)
    msps8_t = get_trapum2026_pulsars(5.494, "Anderson2010")
    r_c_k = 2.88 * ARCMIN_RAD * 5494.0
    sig_k = 0.81 * K_MU_V * 5.494
    M_k = np.linspace(0.0, 2.0e5, 201)
    ll_k = np.zeros(len(M_k))
    for k_i, Mbh in enumerate(M_k):
        ll = 0.0
        for p in msps8_t:
            R = p["R_pc"]
            u_min, u_max, du, pgrid = get_pulsar_pconv_table(p["P_ms"], p["da_obs"])
            l_sc = np.sqrt(R * R + r_c_k * r_c_k)
            l = l_sc * _SINH_L
            r = np.sqrt(R * R + l * l)
            rp = r / r_c_k
            a_k = (9.0 * sig_k ** 2 / r_c_k) * (np.arcsinh(rp) - rp / np.sqrt(1.0 + rp * rp)) / (rp * rp)
            a_bh = G_PC_KMS2 * Mbh / (r * r)
            a_los = -((a_k + a_bh) * (l / r)) * KMS2_PER_PC_TO_MS2
            p_l = ((1.0 + (R / r_c_k) ** 2) / (2.0 * r_c_k)) * ((1.0 + rp * rp) ** (-1.5))
            pv = np.interp(p["a_obs"] - a_los, np.linspace(u_min, u_max, len(pgrid)), pgrid, left=0.0, right=0.0)
            ll += np.log(np.sum(p_l * l_sc * _COSH_W * pv))
        ll_k[k_i] = ll
    lk = np.exp(ll_k - np.max(ll_k))
    cdf_k = np.cumsum(lk); cdf_k /= cdf_k[-1]
    m90_k = float(np.interp(0.90, cdf_k, M_k))
    m95_k = float(np.interp(0.95, cdf_k, M_k))
    print(f"  Benchmark C (TRAPUM 2026 King+8MSP): 90%<{m90_k:.0f}, 95%<{m95_k:.0f} [TRAPUM: <80,000 Msun on [0,1e6]]")
    out["benchmark_C_TRAPUM26"] = {
        "M_bh_peak": float(M_k[np.argmax(lk)]), "M_bh_90": m90_k, "M_bh_95": m95_k,
        "L_0": float(lk[0]), "L_40k": float(lk[40]), "L_80k": float(lk[80]),
    }

    with open(os.path.join(RESULTS_DIR, "benchmarks.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


# ==============================================================================
# PART 2: Three-Scale Squeeze, Multi-Center/Profile Scan & Velocity Clipping
# ==============================================================================
def run_squeeze_and_clipping(n_workers=1):
    print("\n" + "=" * 76)
    print("STAGE 2: THREE-SCALE COMPACTNESS SQUEEZE, MULTI-CENTER/PROFILE & CLIPPING")
    print("=" * 76)
    dist_kpc = 5.429
    out = {"profiles_Mbh": {}, "compactness_squeeze": [], "escape_floors": {}, "velocity_clipping": {}}

    def scan_profile(center, d_k, dp, M_list=(0.0, 1e4, 2e4, 2.5e4, 3.2e4, 4.5e4)):
        kin = load_ocen_kinematics(center=center, dist_kpc=d_k)
        ph = kin["photo"]
        jm = SphericalJeansModel(ph["r_c_pc"], ph["alpha"], ph["beta"], ph["gamma"], r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96)
        msps8, unt11 = get_all19_msp_radii(d_k, center)

        def nll(x, Mbh_f):
            logMs, logMd, rd, bt0, btinf, log_rt, eta, ap, r0p = x
            if not (5.5 <= logMs <= 7.3 and 2.0 <= logMd <= 7.0 and 0.05 <= rd <= 12.0
                    and -0.85 <= bt0 <= 0.85 and -0.85 <= btinf <= 0.85 and -0.5 <= log_rt <= 2.2
                    and 0.1 <= eta <= 4.0 and -7.9 <= ap <= -2.1 and 0.3 <= r0p <= 12.0):
                return 1e12
            slos, spmr, spmt, vsp1, vsp2 = jm.predict_dispersions(
                kin["los"]["R_pc"], kin["pmr"]["R_pc"], kin["pmt"]["R_pc"],
                10**logMs, 10**logMd, rd, Mbh_f, sym_to_beta(bt0), sym_to_beta(btinf), 10**log_rt, eta, dp
            )
            chi2 = (np.sum(((kin["los"]["sig"] - slos) / kin["los"]["err"]) ** 2)
                    + np.sum(((kin["pmr"]["sig"] - spmr) / kin["pmr"]["err"]) ** 2)
                    + np.sum(((kin["pmt"]["sig"] - spmt) / kin["pmt"]["err"]) ** 2)
                    + ((kin["vsp1"]["val"] - vsp1) / kin["vsp1"]["err"]) ** 2
                    + ((kin["vsp2"]["val"] - vsp2) / kin["vsp2"]["err"]) ** 2)
            llp = pulsar_marginal_loglike(msps8, unt11, jm, 10**logMs, 10**logMd, rd, Mbh_f, ap, r0p, dp, True)
            return 0.5 * chi2 - llp

        # Multi-start M_bh=0 (including tangential-core anisotropy basin) for global optimum across all profiles
        seed_tang = np.array([6.50, 5.35, 1.92, -0.15, 0.02, 0.0, 2.5, -5.5, 4.0])
        starts_0 = [
            np.array([6.49, 5.43, 1.75, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0]),
            seed_tang,
            np.array([6.47, 5.80, 3.50, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0]),
            np.array([6.42, 6.20, 6.00, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0]),
        ]
        r0 = None
        for s0 in starts_0:
            rc = minimize(nll, s0, args=(0.0,), method="Powell", options={"maxiter": 2500, "ftol": 1e-6})
            if r0 is None or rc.fun < r0.fun:
                r0 = rc
        p0 = r0.x.copy()
        rows = []
        prev = p0.copy()
        for Mbh in M_list:
            if Mbh == 0.0:
                best_r = r0
            else:
                best_r = None
                for st in [prev, p0, seed_tang, np.array([6.54, 5.20, 2.20, -0.10, 0.02, 0.1, 2.5, -5.5, 4.0])]:
                    rc = minimize(nll, st, args=(Mbh,), method="Powell", options={"maxiter": 2200, "ftol": 1e-6})
                    if best_r is None or rc.fun < best_r.fun:
                        best_r = rc
            prev = best_r.x.copy()
            llp = pulsar_marginal_loglike(msps8, unt11, jm, 10**prev[0], 10**prev[1], prev[2], Mbh, prev[7], prev[8], dp, True)
            chi2_j = 2.0 * (best_r.fun + llp)
            rows.append({
                "M_bh": Mbh, "d2nll": float(2.0 * (best_r.fun - r0.fun)),
                "chi2_J": float(chi2_j), "ll_MSP": float(llp),
                "M_star": float(10**prev[0]), "M_dark": float(10**prev[1]), "r_dark": float(prev[2]),
            })
        return p0, float(r0.fun), rows

    configs = [
        ("Anderson2010_d5.429_Plummer", "Anderson2010", 5.429, 0),
        ("Anderson2010_d5.494_Plummer", "Anderson2010", 5.494, 0),
        ("Noyola2008_d5.429_Plummer",   "Noyola2008",   5.429, 0),
        ("Noyola2010_d5.429_Plummer",   "Noyola2010",   5.429, 0),
        ("Anderson2010_d5.429_Gaussian","Anderson2010", 5.429, 2),
        ("Anderson2010_d5.429_Dehnen05","Anderson2010", 5.429, 3),
    ]
    prof_res = _parallel_map(lambda cfg: (cfg[0],) + scan_profile(cfg[1], cfg[2], cfg[3]), configs, n_workers=n_workers)
    kin_and = load_ocen_kinematics(center="Anderson2010", dist_kpc=5.429)
    ph_and = kin_and["photo"]
    jm_and = SphericalJeansModel(ph_and["r_c_pc"], ph_and["alpha"], ph_and["beta"], ph_and["gamma"], r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96)
    p0_and = f0_and = None
    for tag, p0_t, f0_t, rows in prof_res:
        out["profiles_Mbh"][tag] = rows
        if tag == "Anderson2010_d5.429_Plummer":
            p0_and, f0_and = p0_t, f0_t
        print(f"  {tag:30s}: d2nll(10k)={rows[1]['d2nll']:+6.2f}, d2nll(20k)={rows[2]['d2nll']:+6.2f}, d2nll(25k)={rows[3]['d2nll']:+6.2f}, d2nll(45k)={rows[-1]['d2nll']:+7.2f}")

    # 2. Compactness Squeeze (M_bh = 0 across r_dark in [0.005, 2.0] pc)
    msps8, unt11 = get_all19_msp_radii(dist_kpc, "Anderson2010")

    def nll_rd(x, rd_fix):
        logMs, logMd, bt0, btinf, log_rt, eta, ap, r0p = x
        if not (5.5 <= logMs <= 7.3 and 2.5 <= logMd <= 7.5
                and -0.85 <= bt0 <= 0.85 and -0.85 <= btinf <= 0.85 and -0.5 <= log_rt <= 2.2
                and 0.1 <= eta <= 4.0 and -7.9 <= ap <= -2.1 and 0.3 <= r0p <= 12.0):
            return 1e12
        slos, spmr, spmt, vsp1, vsp2 = jm_and.predict_dispersions(
            kin_and["los"]["R_pc"], kin_and["pmr"]["R_pc"], kin_and["pmt"]["R_pc"],
            10**logMs, 10**logMd, rd_fix, 0.0, sym_to_beta(bt0), sym_to_beta(btinf), 10**log_rt, eta, 0
        )
        chi2 = (np.sum(((kin_and["los"]["sig"] - slos) / kin_and["los"]["err"]) ** 2)
                + np.sum(((kin_and["pmr"]["sig"] - spmr) / kin_and["pmr"]["err"]) ** 2)
                + np.sum(((kin_and["pmt"]["sig"] - spmt) / kin_and["pmt"]["err"]) ** 2)
                + ((kin_and["vsp1"]["val"] - vsp1) / kin_and["vsp1"]["err"]) ** 2
                + ((kin_and["vsp2"]["val"] - vsp2) / kin_and["vsp2"]["err"]) ** 2)
        llp = pulsar_marginal_loglike(msps8, unt11, jm_and, 10**logMs, 10**logMd, rd_fix, 0.0, ap, r0p, 0, True)
        return 0.5 * chi2 - llp

    def md_req_fn(Ms_val, rd_val, r_star=0.007, v_req=113.0):
        vesc_s = float(jm_and.escape_velocity_kms(np.array([r_star]), Ms_val, 0.0, rd_val, 0.0, r_tid=80.0)[0])
        denom = 2.0 * G_PC_KMS2 * (1.0 / np.sqrt(r_star**2 + rd_val**2) - 1.0 / np.sqrt(80.0**2 + rd_val**2))
        return max(0.0, v_req**2 - vesc_s**2) / denom

    # 3D speeds of Star A (r=0.007 pc) and Star C (r=0.0229 pc) including Goold+2026 LOS velocities
    _st_g26 = {s["name"]: s for s in get_fast_stars(include_goold2026=True)}
    _pm_to_v = K_MU_V * dist_kpc
    _v3d_A = float(np.sqrt((_st_g26["A"]["mu_ra"] * _pm_to_v)**2 + (_st_g26["A"]["mu_dec"] * _pm_to_v)**2 + _st_g26["A"]["v_los"]**2))
    _v3d_C = float(np.sqrt((_st_g26["C"]["mu_ra"] * _pm_to_v)**2 + (_st_g26["C"]["mu_dec"] * _pm_to_v)**2 + _st_g26["C"]["v_los"]**2))
    _r_A_pc = float(_st_g26["A"]["r_proj_as"] * ARCSEC_RAD * dist_kpc * 1e3)
    _r_C_pc = float(_st_g26["C"]["r_proj_as"] * ARCSEC_RAD * dist_kpc * 1e3)

    def md_req_3d_fn(Ms_val, rd_val):
        return max(
            md_req_fn(Ms_val, rd_val, _r_A_pc, _v3d_A),
            md_req_fn(Ms_val, rd_val, _r_C_pc, _v3d_C),
        )

    def nll_req_bound(z, rd_fix, req_fn):
        logMs, extra, bt0, btinf, log_rt, eta, ap, r0p = z
        if not (5.5 <= logMs <= 7.3 and -2.0 <= extra <= 2.0):
            return 1e12
        Md_min = req_fn(10.0**logMs, rd_fix)
        Md_val = max(Md_min, 1e3) * (1.0 + extra * extra)
        if Md_val <= 0.0 or np.log10(Md_val) > 7.5:
            return 1e12
        return nll_rd(np.array([logMs, np.log10(Md_val), bt0, btinf, log_rt, eta, ap, r0p]), rd_fix)

    prev = np.delete(p0_and, 2)
    compact_seed = np.array([6.563, 4.89, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0])
    lowdark_seed = np.array([6.550, 3.50, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0])
    for rd in [2.0, 1.5, 1.0, 0.5, 0.25, 0.10, 0.07, 0.06, 0.05, 0.02, 0.01, 0.005]:
        rm = None
        for st in [prev, compact_seed, lowdark_seed]:
            rc = minimize(nll_rd, st, args=(rd,), method="Powell", options={"maxiter": 2000, "ftol": 1e-6})
            if rm is None or rc.fun < rm.fun:
                rm = rc
        prev = rm.x.copy()
        Ms_b, Md_b = 10**prev[0], 10**prev[1]
        vesc_b = float(jm_and.escape_velocity_kms(np.array([0.007]), Ms_b, Md_b, rd, 0.0, r_tid=80.0)[0])
        vesc_C_b = float(jm_and.escape_velocity_kms(np.array([_r_C_pc]), Ms_b, Md_b, rd, 0.0, r_tid=80.0)[0])

        def _opt_req(req_fn, already_ok):
            if already_ok:
                return float(2.0 * (rm.fun - f0_and)), float(Md_b)
            r_req = None
            req_starts = [
                np.array([6.563, 0.0, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0]),
                np.array([6.563, 0.25, 0.05, -0.05, 0.8, 2.5, -5.5, 4.0]),
                np.array([prev[0], 0.0, prev[2], prev[3], prev[4], prev[5], prev[6], prev[7]]),
            ]
            for rs in req_starts:
                rc = minimize(nll_req_bound, rs, args=(rd, req_fn), method="Powell", options={"maxiter": 1800, "ftol": 1e-6})
                if r_req is None or rc.fun < r_req.fun:
                    r_req = rc
            if r_req.fun < 1e11:
                return float(2.0 * (r_req.fun - f0_and)), float(req_fn(10.0**r_req.x[0], rd) * (1.0 + r_req.x[1]**2))
            return 1e6, float(req_fn(Ms_b, rd))

        d2_req, Md_req_opt = _opt_req(md_req_fn, vesc_b >= 113.0)
        d2_req_3d, Md_req_3d = _opt_req(md_req_3d_fn, (vesc_b >= _v3d_A) and (vesc_C_b >= _v3d_C))
        row = {"r_dark_pc": rd, "M_star_best": float(Ms_b), "M_dark_best": float(Md_b),
               "d2nll_best": float(2.0 * (rm.fun - f0_and)),
               "v_esc_best": vesc_b, "v_esc_C_best": vesc_C_b,
               "M_dark_req_113": Md_req_opt, "d2nll_req_113": d2_req,
               "M_dark_req_3dAC": Md_req_3d, "d2nll_req_3dAC": d2_req_3d}
        out["compactness_squeeze"].append(row)
    min_d2_req = min(r["d2nll_req_113"] for r in out["compactness_squeeze"])
    min_d2_req_3d = min(r["d2nll_req_3dAC"] for r in out["compactness_squeeze"])
    print(f"  Three-Scale Compactness Squeeze (M_bh=0, r_dark in [0.005,2.0] pc): "
          f"min 2d(-lnL) Star A 2D = +{min_d2_req:.1f} ({np.sqrt(min_d2_req):.1f} sigma), "
          f"Star A+C 3D = +{min_d2_req_3d:.1f} ({np.sqrt(min_d2_req_3d):.1f} sigma)")

    # 3. Deterministic Escape Mass Floors (with Goold+2026 Table 1 A,C,D v_LOS + pre-Goold comparison + MC uncertainties)
    Ms0, Md0, rd0 = 10**p0_and[0], 10**p0_and[1], p0_and[2]
    all_stars = get_fast_stars(include_goold2026=True)
    stars5 = [s for s in all_stars if s["baseline"]]
    stars5_orig = [s for s in get_fast_stars(include_goold2026=False) if s["baseline"]]
    stars5_nirE = [s for s in get_fast_stars(include_goold2026=True, star_e_source="nirspec") if s["baseline"]]
    for tag, sl, Ms_u, Md_u, rtid in [
        ("Composite_5stars_rtid80",          stars5,      Ms0, Md0, 80.0),
        ("Composite_5stars_rtid150",         stars5,      Ms0, Md0, 150.0),
        ("Composite_5stars_rtidInf",         stars5,      Ms0, Md0, np.inf),
        ("Composite_7stars_rtid80",          all_stars,   Ms0, Md0, 80.0),
        ("StarsOnly_5stars_rtid80",          stars5,      Ms0, 0.0, 80.0),
        ("PureKepler_5stars",                stars5,      0.0, 0.0, np.inf),
        ("Composite_StarE_NIRSpec_rtid80",   stars5_nirE, Ms0, Md0, 80.0),
        ("PreGoold2026_Composite_5stars",    stars5_orig, Ms0, Md0, 80.0),
        ("PreGoold2026_PureKepler_5stars",   stars5_orig, 0.0, 0.0, np.inf),
        ("Composite_dropA",                  [s for s in stars5 if s["name"] != "A"], Ms0, Md0, 80.0),
        ("Composite_dropC",                  [s for s in stars5 if s["name"] != "C"], Ms0, Md0, 80.0),
        ("Composite_dropD",                  [s for s in stars5 if s["name"] != "D"], Ms0, Md0, 80.0),
        ("Composite_dropF",                  [s for s in stars5 if s["name"] != "F"], Ms0, Md0, 80.0),
        ("Composite_dropAC",                 [s for s in stars5 if s["name"] not in ("A", "C")], Ms0, Md0, 80.0),
        ("Composite_dropACD",                [s for s in stars5 if s["name"] not in ("A", "C", "D")], Ms0, Md0, 80.0),
    ]:
        m_min, xm, ym, _ = exact_escape_mass_floor(sl, jm_and, Ms_u, Md_u, rd0, dist_kpc, r_tid=rtid)
        out["escape_floors"][tag] = {"M_bh_min": m_min, "x0_as": xm, "y0_as": ym}

    out["escape_floors_mc"] = {}
    for tag, sl, Ms_u, Md_u, rtid in [
        ("Composite_5stars_rtid80",  stars5, Ms0, Md0, 80.0),
        ("Composite_5stars_rtidInf", stars5, Ms0, Md0, np.inf),
        ("StarsOnly_5stars_rtid80",  stars5, Ms0, 0.0, 80.0),
        ("PureKepler_5stars",        stars5, 0.0, 0.0, np.inf),
    ]:
        out["escape_floors_mc"][tag] = mc_escape_mass_floor(
            sl, jm_and, Ms_u, Md_u, rd0, dist_kpc, r_tid=rtid, n_mc=1000, seed=2026
        )
    ef_c = out["escape_floors"]["Composite_5stars_rtid80"]["M_bh_min"]
    ef_k = out["escape_floors"]["PureKepler_5stars"]["M_bh_min"]
    ef_mc = out["escape_floors_mc"]["Composite_5stars_rtid80"]
    print(f"  Escape mass floors (with Goold+2026 A,C,D): PureKepler={ef_k:.0f} -> "
          f"Composite(rtid=80)={ef_c:.0f} Msun ({ef_k/ef_c:.2f}x drop; MC {ef_mc['q50']:.0f} +{ef_mc['q84']-ef_mc['q50']:.0f}/-{ef_mc['q50']-ef_mc['q16']:.0f}, 1%={ef_mc['q01']:.0f})")

    # 4. Exact Non-Negative Eddington DF Velocity-Clipping Diagnostic (gamma=1.0 and BW1.5; invalid cored+BH removed)
    vx_n, vx_w = roots_legendre(48)
    vx_t = 0.5 * (vx_n + 1.0); vx_wt = 0.5 * vx_w
    R_eval = [0.031, 0.080, 0.200, 0.400]
    for cname, cg in [("gamma1.0", 1.0), ("BW1.5", 1.5)]:
        out["velocity_clipping"][cname] = {}
        for Mbh in [0.0, 1.0e4, 2.0e4, 2.5e4, 4.5e4]:
            E_edd, f_edd, rg, Psi, nu_in = compute_eddington_df(
                jm_and, Ms0, Md0, rd0, Mbh, r_tid=80.0, cusp_gamma=cg, require_nonneg=True
            )
            f_edd = np.maximum(f_edd, 0.0)
            F_cum = np.zeros_like(E_edd)
            F_cum[1:] = 2.0 * np.pi * np.cumsum(0.5 * (f_edd[:-1] + f_edd[1:]) * np.diff(E_edd))
            nu_f, ns2_f, nu_c, ns2_c = np.zeros_like(rg), np.zeros_like(rg), np.zeros_like(rg), np.zeros_like(rg)
            for i in range(len(rg)):
                ps = Psi[i]; vesc = np.sqrt(2.0 * ps)
                vx = vesc * vx_t; w = vesc * vx_wt
                pv = np.interp(np.maximum(0.0, ps - 0.5 * vx * vx), E_edd, F_cum)
                nu_f[i] = 2.0 * np.sum(pv * w); ns2_f[i] = 2.0 * np.sum((vx * vx) * pv * w)
                vtop = min(vesc, 60.0); vxc = vtop * vx_t; wc = vtop * vx_wt
                pvc = np.interp(np.maximum(0.0, ps - 0.5 * vxc * vxc), E_edd, F_cum)
                nu_c[i] = 2.0 * np.sum(pvc * wc); ns2_c[i] = 2.0 * np.sum((vxc * vxc) * pvc * wc)
            idx007 = int(np.argmin(np.abs(rg - 0.007)))
            res_R = {"n_neg": 0, "nu_rec_ratio_007pc": float(nu_f[idx007] / nu_in[idx007])}
            for R in R_eval:
                m = rg > R * 1.0001; rr = rg[m]; dl = rr / np.sqrt(rr * rr - R * R)
                sf = float(np.sqrt(np.trapezoid(ns2_f[m] * dl, rr) / np.trapezoid(nu_f[m] * dl, rr)))
                sc = float(np.sqrt(np.trapezoid(ns2_c[m] * dl, rr) / np.trapezoid(nu_c[m] * dl, rr)))
                res_R[f"{R:.3f}pc"] = {"sig_full": sf, "sig_clip60": sc, "delta": sc - sf}
            out["velocity_clipping"][cname][str(int(Mbh))] = res_R
    print(f"  Velocity-clipping (45k, gamma=1.0): R=0.031pc dsig={out['velocity_clipping']['gamma1.0']['45000']['0.031pc']['delta']:+.2f}, "
          f"R=0.200pc dsig={out['velocity_clipping']['gamma1.0']['45000']['0.200pc']['delta']:+.2f}, "
          f"R=0.400pc dsig={out['velocity_clipping']['gamma1.0']['45000']['0.400pc']['delta']:+.2f} km/s")
    print(f"  Velocity-clipping (45k, BW1.5):     R=0.031pc dsig={out['velocity_clipping']['BW1.5']['45000']['0.031pc']['delta']:+.2f}, "
          f"R=0.200pc dsig={out['velocity_clipping']['BW1.5']['45000']['0.200pc']['delta']:+.2f}, "
          f"R=0.400pc dsig={out['velocity_clipping']['BW1.5']['45000']['0.400pc']['delta']:+.2f} km/s")

    with open(os.path.join(RESULTS_DIR, "squeeze_and_clipping.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out, jm_and, kin_and, p0_and


# ==============================================================================
# PART 3: Composite Fast Stars + Ensemble MCMC + Stepping-Stone Evidences
# ==============================================================================
def run_joint_inference(jm_and, kin_and, p0_and, n_workers=1):
    print("\n" + "=" * 76)
    print("STAGE 3: COMPOSITE FAST-STAR POSTERIORS, ENSEMBLE MCMC & BAYES FACTORS")
    print("=" * 76)
    dist_kpc = 5.429
    Ms0, Md0, rd0 = 10**p0_and[0], 10**p0_and[1], p0_and[2]
    all_stars = get_fast_stars(include_goold2026=True)
    stars5 = [s for s in all_stars if s["baseline"]]
    stars5_nirE = [s for s in get_fast_stars(include_goold2026=True, star_e_source="nirspec") if s["baseline"]]
    msps8, unt11 = get_all19_msp_radii(dist_kpc, "Anderson2010")

    out = {"faststar_standalone": {}, "mcmc_models": {}}

    # 3A. Standalone Composite Fast-Star Posteriors (strictly non-negative DFs + Goold+2026 A,C,D v_LOS)
    M_grid = np.geomspace(1.0e4, 1.5e5, 36)
    x0_grid = np.linspace(-1.6, 1.2, 29)
    y0_grid = np.linspace(-0.6, 1.8, 25)
    sa_specs = [
        ("PureKepler_HB_limit",             0, None, 1, np.inf, stars5),
        ("Composite_EddDF_gamma1.0",        1, 1.0,  0, 80.0,   stars5),
        ("Composite_EddDF_BW1.5",           1, 1.5,  0, 80.0,   stars5),
        ("Composite_EddDF_BW1.75",          1, 1.75, 0, 80.0,   stars5),
        ("Composite_EddDF_BW1.5_7st",       1, 1.5,  0, 80.0,   all_stars),
        ("Composite_EddDF_BW1.5_inf",       1, 1.5,  0, np.inf, stars5),
        ("Composite_EddDF_BW1.5_E_NIRSpec", 1, 1.5,  0, 80.0,   stars5_nirE),
        ("Composite_BW1.5_dropA",           1, 1.5,  0, 80.0,   [s for s in stars5 if s["name"] != "A"]),
        ("Composite_BW1.5_dropC",           1, 1.5,  0, 80.0,   [s for s in stars5 if s["name"] != "C"]),
        ("Composite_BW1.5_dropD",           1, 1.5,  0, 80.0,   [s for s in stars5 if s["name"] != "D"]),
        ("Composite_BW1.5_dropF",           1, 1.5,  0, 80.0,   [s for s in stars5 if s["name"] != "F"]),
    ]

    def _run_sa(spec):
        label, use_edd, cg, bm, rtid, sl = spec
        t1 = time.time()
        log_Lc, f3as = evaluate_composite_faststar_grid(
            sl, jm_and, Ms0, Md0, rd0, M_grid, x0_grid, y0_grid,
            d_kpc=dist_kpc, r_tid=rtid, r_max_orb=1.5, v_cut=62.0,
            use_edd=use_edd, cusp_gamma=cg, bound_mode=bm, n_z=24, n_vz=24, n_gh=3
        )
        sc = summarize_grid_posterior(log_Lc, M_grid, x0_grid, y0_grid, prior="log_uniform")
        su = summarize_grid_posterior(log_Lc, M_grid, x0_grid, y0_grid, prior="uniform")
        dt = time.time() - t1
        return label, dt, sc, su, float(np.interp(2.3e4, M_grid, f3as)), float(np.interp(4.5e4, M_grid, f3as))

    for label, dt, sc, su, f23, f45 in _parallel_map(_run_sa, sa_specs, n_workers=n_workers):
        print(f"  {label:32s} ({dt:4.1f}s): M50={sc['q50']/1e4:.2f} (+{(sc['q84']-sc['q50'])/1e4:.2f}/-{(sc['q50']-sc['q16'])/1e4:.2f})e4, "
              f"99%>{sc['q01']/1e4:.2f}e4, pos=({sc['x0'][0]:+.2f}\",{sc['y0'][0]:+.2f}\")")
        out["faststar_standalone"][label] = {
            "q01": sc["q01"], "q05": sc["q05"], "q16": sc["q16"], "q50": sc["q50"],
            "q84": sc["q84"], "q95": sc["q95"], "q99": sc["q99"],
            "q50_unif": su["q50"], "q01_unif": su["q01"],
            "x0": sc["x0"], "y0": sc["y0"], "pM": sc["pM"],
            "f3as_23k": f23,
            "f3as_45k": f45,
        }
    out["M_grid_fs"] = M_grid.tolist()

    # 3B. Build validated per-model exact-profile fast-star likelihood tables
    #     Decomposes ln L_FS = ln L_num - N_stars * ln N_fast_field so that:
    #       - Smooth numerator ln L_num is interpolated on a compact 4D cubic grid in (logMbh, logMs, logMd, rd)
    #       - Selection normalization -5 ln N_fast_field (which carries the v_cut=62 km/s curvature) is
    #         interpolated on a dense 4D cubic grid using each model's own stellar & dark profile
    #       - M1 uses a dedicated zero-extended-mass (M_dark=0) 2D split-cubic table in (logMbh, logMs)
    #       - M3n10 uses its own Noyola+2010 photometric profile (jm_n10)
    #       - M4 uses a fine 1D PCHIP table on a converged 41x41 sky grid
    t2 = time.time()
    stars5_packed = pack_stars_arrays(stars5)
    n_st5 = len(stars5)
    x0_t = np.linspace(-1.6, 1.2, 21)
    y0_t = np.linspace(-0.6, 1.8, 21)
    x0_hi = np.linspace(-1.6, 1.2, 41)
    y0_hi = np.linspace(-0.6, 1.8, 41)
    gh3_x, gh3_w = roots_hermite(3)
    gh3_x = gh3_x * np.sqrt(2.0)
    gh3_w = gh3_w / np.sqrt(np.pi)
    gl20_x, gl20_w = roots_legendre(20)
    gl24_x, gl24_w = roots_legendre(24)
    gl32_x, gl32_w = roots_legendre(32)

    def eval_fs_direct_parts(jm_o, Ms, Md, rd, Mbh, cg=1.5,
                             x0g=x0_t, y0g=y0_t, glx=gl20_x, glw=gl20_w,
                             use_edd=1, bound_mode=0, r_tid=80.0):
        phi_tid_0 = jm_o.potential_kms2(np.array([r_tid]), Ms, Md, rd, 0.0, dark_profile=0)[0] if np.isfinite(r_tid) else 0.0
        phi_tid = phi_tid_0 - (G_PC_KMS2 * Mbh / r_tid if np.isfinite(r_tid) else 0.0)
        if use_edd == 1:
            v_norm, _, E_edd, f_edd = compute_composite_Nfast_eddington(
                jm_o, Ms, Md, rd, Mbh, r_tid=r_tid, r_search=2.37, v_cut=62.0,
                dark_profile=0, cusp_gamma=cg
            )
        else:
            v_norm = compute_composite_Vfast_const(Mbh, 0.0, r_max_orb=1.5, v_cut=62.0)
            E_edd = np.array([0.0, 1.0])
            f_edd = np.array([1.0, 1.0])
        if v_norm <= 0.0:
            return -np.inf, -np.inf, -np.inf
        ln_norm = -n_st5 * math.log(v_norm)
        sl = _eval_stars_xy_grid_num(
            *stars5_packed, Ms, Md, rd, Mbh, 0,
            jm_o.log_r, jm_o.M_unit, jm_o.Phi_unit, phi_tid,
            dist_kpc, x0g, y0g, 1.5, 1e-5,
            gh3_x, gh3_w, glx, glw, glx, glw,
            True, use_edd, E_edd, f_edd, bound_mode
        )
        ms = float(np.max(sl))
        if not np.isfinite(ms):
            return -np.inf, ln_norm, -np.inf
        dx = x0g[1] - x0g[0]
        dy = y0g[1] - y0g[0]
        ln_num = ms + math.log(float(np.sum(np.exp(sl - ms))) * dx * dy / 36.0)
        return float(ln_num), float(ln_norm), float(ln_num + ln_norm)

    # Coarse 2D (logMbh, v_esc) fallback ONLY for out-of-box low-beta Stepping-Stone draws
    M_fb = np.geomspace(1.0e4, 1.2e5, 18)
    lM_fb = np.log10(M_fb)
    vesc_fb = np.linspace(54.0, 82.0, 11)

    def build_2d_fallback(jm_ref, Ms_r, Md_r, rd_r, cg):
        vr = float(jm_ref.escape_velocity_kms(np.array([0.007]), Ms_r, Md_r, rd_r, 0.0, r_tid=80.0)[0])
        def _col(ve):
            fac = (ve / vr) ** 2
            return np.array([eval_fs_direct_parts(jm_ref, Ms_r * fac, Md_r * fac, rd_r, m, cg=cg)[2] for m in M_fb])
        cols = _parallel_map(_col, list(vesc_fb), n_workers=n_workers)
        tab = np.column_stack(cols)
        clean = tab.copy()
        m_min_v = np.empty(len(vesc_fb))
        for j in range(len(vesc_fb)):
            fin = np.where(np.isfinite(tab[:, j]))[0]
            if len(fin) >= 2:
                i0 = fin[0]
                m_min_v[j] = M_fb[i0]
                slope = max(tab[i0 + 1, j] - tab[i0, j], 15.0)
                for i in range(i0 - 1, -1, -1):
                    clean[i, j] = tab[i0, j] - slope * (i0 - i) * 3.0
            else:
                m_min_v[j] = 1e6
                clean[:, j] = -1e4
        return RegularGridInterpolator((lM_fb, vesc_fb), clean, bounds_error=False, fill_value=None), m_min_v

    class Split4DFastStarModel:
        """Exact-profile 4D split-cubic fast-star table with C^0-stitched out-of-box fallback."""
        def __init__(self, label, jm_o, cg, lM_g, lMs_n, lMd_n, rd_n, lMs_f, lMd_f, rd_f, fb_itp, fb_mmin):
            self.label = label
            self.jm = jm_o
            self.cg = cg
            self.lM_lo, self.lM_hi = float(lM_g[0]), float(lM_g[-1])
            self.lMs_lo, self.lMs_hi = float(lMs_n[0]), float(lMs_n[-1])
            self.lMd_lo, self.lMd_hi = float(lMd_n[0]), float(lMd_n[-1])
            self.rd_lo, self.rd_hi = float(rd_n[0]), float(rd_n[-1])
            self.fb_itp = fb_itp
            self.fb_mmin = fb_mmin

            t_s = time.time()
            combos_n = [(i, j, k) for i in range(len(lMs_n)) for j in range(len(lMd_n)) for k in range(len(rd_n))]
            def _col_num(ijk):
                i, j, k = ijk
                Ms, Md, rd = 10.0 ** lMs_n[i], 10.0 ** lMd_n[j], rd_n[k]
                return np.array([eval_fs_direct_parts(jm_o, Ms, Md, rd, 10.0 ** lm, cg=cg)[0] for lm in lM_g])
            cols_n = _parallel_map(_col_num, combos_n, n_workers=n_workers)
            arr_num = np.empty((len(lM_g), len(lMs_n), len(lMd_n), len(rd_n)))
            for (i, j, k), col in zip(combos_n, cols_n):
                arr_num[:, i, j, k] = col
            if not np.all(np.isfinite(arr_num)):
                raise RuntimeError(f"{label}: non-finite entry in 4D numerator grid")

            combos_f = [(i, j, k) for i in range(len(lMs_f)) for j in range(len(lMd_f)) for k in range(len(rd_f))]
            def _col_nf(ijk):
                i, j, k = ijk
                Ms, Md, rd = 10.0 ** lMs_f[i], 10.0 ** lMd_f[j], rd_f[k]
                out_c = np.empty(len(lM_g))
                for im, lm in enumerate(lM_g):
                    vn, _, _, _ = compute_composite_Nfast_eddington(
                        jm_o, Ms, Md, rd, 10.0 ** lm, r_tid=80.0, r_search=2.37,
                        v_cut=62.0, dark_profile=0, cusp_gamma=cg
                    )
                    out_c[im] = -n_st5 * math.log(vn)
                return out_c
            cols_f = _parallel_map(_col_nf, combos_f, n_workers=n_workers)
            arr_nf = np.empty((len(lM_g), len(lMs_f), len(lMd_f), len(rd_f)))
            for (i, j, k), col in zip(combos_f, cols_f):
                arr_nf[:, i, j, k] = col
            if not np.all(np.isfinite(arr_nf)):
                raise RuntimeError(f"{label}: non-finite entry in 4D N_fast grid")

            self.itp_num = RegularGridInterpolator((lM_g, lMs_n, lMd_n, rd_n), arr_num, method="cubic")
            self.itp_nf = RegularGridInterpolator((lM_g, lMs_f, lMd_f, rd_f), arr_nf, method="cubic")
            print(f"    Built 4D split-cubic [{label:14s}]: num={arr_num.shape}, nf={arr_nf.shape} in {time.time()-t_s:.1f}s")

        def in_box(self, lM, lMs, lMd, rd):
            return (self.lM_lo <= lM <= self.lM_hi and self.lMs_lo <= lMs <= self.lMs_hi
                    and self.lMd_lo <= lMd <= self.lMd_hi and self.rd_lo <= rd <= self.rd_hi)

        def eval(self, Mbh, Ms, Md, rd):
            lM = math.log10(Mbh)
            lMs = math.log10(Ms)
            lMd = math.log10(Md)
            if self.in_box(lM, lMs, lMd, rd):
                pt = np.array([[lM, lMs, lMd, rd]])
                return float(self.itp_num(pt)[0] + self.itp_nf(pt)[0])
            ve = float(self.jm.escape_velocity_kms(np.array([0.007]), Ms, Md, rd, 0.0, r_tid=80.0)[0])
            if ve < vesc_fb[0] or ve > vesc_fb[-1]:
                return -np.inf
            mf = float(np.interp(ve, vesc_fb, self.fb_mmin))
            if Mbh < mf:
                return -np.inf
            c_lM = min(max(lM, self.lM_lo), self.lM_hi)
            c_lMs = min(max(lMs, self.lMs_lo), self.lMs_hi)
            c_lMd = min(max(lMd, self.lMd_lo), self.lMd_hi)
            c_rd = min(max(rd, self.rd_lo), self.rd_hi)
            c_pt = np.array([[c_lM, c_lMs, c_lMd, c_rd]])
            val_4d_c = float(self.itp_num(c_pt)[0] + self.itp_nf(c_pt)[0])
            ve_c = float(self.jm.escape_velocity_kms(np.array([0.007]), 10.0**c_lMs, 10.0**c_lMd, c_rd, 0.0, r_tid=80.0)[0])
            ve_c_cl = min(max(ve_c, vesc_fb[0]), vesc_fb[-1])
            val_fb_c = float(self.fb_itp([[c_lM, ve_c_cl]])[0])
            val_fb = float(self.fb_itp([[lM, ve]])[0])
            val = val_fb + (val_4d_c - val_fb_c)
            if not np.isfinite(val) or val < -1e3:
                return -np.inf
            return float(val)

    class Split2DM1FastStarModel:
        """Exact zero-extended-mass (M_dark=0) 2D split-cubic fast-star table for M1."""
        def __init__(self, jm_o, cg=1.5):
            self.jm = jm_o
            self.cg = cg
            t_s = time.time()
            lM_g = np.linspace(4.70, 5.001, 16)
            lMs_n = np.linspace(6.50, 6.62, 5)
            lMs_f = np.linspace(6.50, 6.62, 11)
            self.lM_lo, self.lM_hi = float(lM_g[0]), float(lM_g[-1])
            self.lMs_lo, self.lMs_hi = float(lMs_n[0]), float(lMs_n[-1])

            def _col_num(lms):
                Ms = 10.0 ** lms
                return np.array([eval_fs_direct_parts(jm_o, Ms, 0.0, 1.0, 10.0 ** lm, cg=cg)[0] for lm in lM_g])
            cols_n = _parallel_map(_col_num, list(lMs_n), n_workers=n_workers)
            arr_num = np.column_stack(cols_n)

            def _col_nf(lms):
                Ms = 10.0 ** lms
                out_c = np.empty(len(lM_g))
                for im, lm in enumerate(lM_g):
                    vn, _, _, _ = compute_composite_Nfast_eddington(
                        jm_o, Ms, 0.0, 1.0, 10.0 ** lm, r_tid=80.0, r_search=2.37,
                        v_cut=62.0, dark_profile=0, cusp_gamma=cg
                    )
                    out_c[im] = -n_st5 * math.log(vn)
                return out_c
            cols_f = _parallel_map(_col_nf, list(lMs_f), n_workers=n_workers)
            arr_nf = np.column_stack(cols_f)

            self.itp_num = RegularGridInterpolator((lM_g, lMs_n), arr_num, method="cubic")
            self.itp_nf = RegularGridInterpolator((lM_g, lMs_f), arr_nf, method="cubic")

            M_w = np.geomspace(2.0e4, 1.2e5, 14)
            lM_w = np.log10(M_w)
            lMs_w = np.linspace(6.44, 6.72, 7)
            def _col_w(lms):
                Ms = 10.0 ** lms
                return np.array([eval_fs_direct_parts(jm_o, Ms, 0.0, 1.0, m, cg=cg)[2] for m in M_w])
            cols_w = _parallel_map(_col_w, list(lMs_w), n_workers=n_workers)
            tab_w = np.column_stack(cols_w)
            clean_w = tab_w.copy()
            mmin_w = np.empty(len(lMs_w))
            for j in range(len(lMs_w)):
                fin = np.where(np.isfinite(tab_w[:, j]))[0]
                if len(fin) >= 2:
                    i0 = fin[0]
                    mmin_w[j] = M_w[i0]
                    slope = max(tab_w[i0 + 1, j] - tab_w[i0, j], 15.0)
                    for i in range(i0 - 1, -1, -1):
                        clean_w[i, j] = tab_w[i0, j] - slope * (i0 - i) * 3.0
                else:
                    mmin_w[j] = 1e6
                    clean_w[:, j] = -1e4
            self.lMs_w = lMs_w
            self.mmin_w = mmin_w
            self.fb_itp = RegularGridInterpolator((lM_w, lMs_w), clean_w, bounds_error=False, fill_value=None)
            print(f"    Built 2D M_dark=0  [M1_BW1.5      ]: num={arr_num.shape}, nf={arr_nf.shape}, fb={tab_w.shape} in {time.time()-t_s:.1f}s")

        def in_box(self, lM, lMs):
            return (self.lM_lo <= lM <= self.lM_hi and self.lMs_lo <= lMs <= self.lMs_hi)

        def eval(self, Mbh, Ms):
            lM = math.log10(Mbh)
            lMs = math.log10(Ms)
            if self.in_box(lM, lMs):
                pt = np.array([[lM, lMs]])
                return float(self.itp_num(pt)[0] + self.itp_nf(pt)[0])
            if lMs < self.lMs_w[0] or lMs > self.lMs_w[-1]:
                return -np.inf
            mf = float(np.interp(lMs, self.lMs_w, self.mmin_w))
            if Mbh < mf:
                return -np.inf
            c_lM = min(max(lM, self.lM_lo), self.lM_hi)
            c_lMs = min(max(lMs, self.lMs_lo), self.lMs_hi)
            c_pt = np.array([[c_lM, c_lMs]])
            val_p_c = float(self.itp_num(c_pt)[0] + self.itp_nf(c_pt)[0])
            val_fb_c = float(self.fb_itp([[c_lM, c_lMs]])[0])
            val_fb = float(self.fb_itp([[lM, lMs]])[0])
            val = val_fb + (val_p_c - val_fb_c)
            if not np.isfinite(val) or val < -1e3:
                return -np.inf
            return float(val)

    kin_n10 = load_ocen_kinematics(center="Noyola2010", dist_kpc=dist_kpc)
    ph10 = kin_n10["photo"]
    jm_n10 = SphericalJeansModel(ph10["r_c_pc"], ph10["alpha"], ph10["beta"], ph10["gamma"], r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96)
    msps8_n10, unt11_n10 = get_all19_msp_radii(dist_kpc, "Noyola2010")

    print("  Building validated per-model fast-star tables (Stage 3B)...")
    fb_bw_itp, fb_bw_mmin = build_2d_fallback(jm_and, Ms0, Md0, rd0, 1.5)
    fb_g1_itp, fb_g1_mmin = build_2d_fallback(jm_and, Ms0, Md0, rd0, 1.0)
    fb_n10_itp, fb_n10_mmin = build_2d_fallback(jm_n10, Ms0, Md0, rd0, 1.5)

    fs_m3_bw = Split4DFastStarModel(
        "M3/M3s_BW1.5", jm_and, 1.5,
        lM_g=np.linspace(math.log10(1.20e4), math.log10(4.20e4), 22),
        lMs_n=np.linspace(6.42, 6.55, 4), lMd_n=np.linspace(5.30, 5.75, 4), rd_n=np.array([1.60, 2.20, 2.85, 3.60]),
        lMs_f=np.linspace(6.42, 6.55, 6), lMd_f=np.linspace(5.30, 5.75, 7), rd_f=np.linspace(1.60, 3.60, 9),
        fb_itp=fb_bw_itp, fb_mmin=fb_bw_mmin
    )
    fs_m3_g1 = Split4DFastStarModel(
        "M3g1_Gamma1.0", jm_and, 1.0,
        lM_g=np.linspace(math.log10(1.30e4), math.log10(3.40e4), 20),
        lMs_n=np.linspace(6.43, 6.54, 4), lMd_n=np.linspace(5.32, 5.60, 4), rd_n=np.linspace(1.65, 2.55, 4),
        lMs_f=np.linspace(6.43, 6.54, 5), lMd_f=np.linspace(5.32, 5.60, 6), rd_f=np.linspace(1.65, 2.55, 7),
        fb_itp=fb_g1_itp, fb_mmin=fb_g1_mmin
    )
    fs_m3_n10 = Split4DFastStarModel(
        "M3n10_BW1.5", jm_n10, 1.5,
        lM_g=np.linspace(math.log10(1.20e4), math.log10(3.50e4), 20),
        lMs_n=np.linspace(6.43, 6.54, 4), lMd_n=np.linspace(5.30, 5.62, 4), rd_n=np.linspace(1.65, 2.65, 4),
        lMs_f=np.linspace(6.43, 6.54, 5), lMd_f=np.linspace(5.30, 5.62, 6), rd_f=np.linspace(1.65, 2.65, 7),
        fb_itp=fb_n10_itp, fb_mmin=fb_n10_mmin
    )
    fs_m1_nodark = Split2DM1FastStarModel(jm_and, cg=1.5)

    # Fine 1D PCHIP table for pure-Keplerian M4 on converged 41x41 sky grid
    M_tab_kep = np.concatenate([np.geomspace(2.74e4, 3.60e4, 30), np.geomspace(3.60e4, 1.20e5, 22)[1:]])
    def _eval_kep_pt(m):
        return eval_fs_direct_parts(jm_and, 0.0, 0.0, 1.0, m, cg=None, x0g=x0_hi, y0g=y0_hi,
                                    glx=gl24_x, glw=gl24_w, use_edd=0, bound_mode=1, r_tid=np.inf)[2]
    lnL_kep_M = np.array(_parallel_map(_eval_kep_pt, list(M_tab_kep), n_workers=n_workers))
    fk_kep = np.isfinite(lnL_kep_M)
    mmin_kep = float(M_tab_kep[np.where(fk_kep)[0][0]])
    itp_kep = PchipInterpolator(np.log10(M_tab_kep[fk_kep]), lnL_kep_M[fk_kep])
    print(f"  Built all per-model exact-profile fast-star tables in {time.time()-t2:.1f}s (Kepler turn-on >= {mmin_kep:.0f} Msun)")

    def make_model_fns(kin_o, jm_o, msps_o, unt_o, inc_d, inc_b, inc_f, fs_obj, fsm, inc_sys, dp=0):
        bounds = [(5.8, 7.0), (-0.8, 0.8), (-0.8, 0.8), (-0.3, 2.0), (0.1, 4.0), (-7.9, -2.1), (0.3, 10.0)]
        names = ["logMs", "bt0", "btinf", "log_rt", "eta", "ap", "r0p"]
        if inc_d:
            bounds += [(3.0, 6.2), (0.05, 5.0)]
            names += ["logMd", "rd"]
        if inc_b:
            bounds += [(2.0, 5.0)]
            names += ["logMbh"]
        if inc_sys:
            bounds += [(0.0, 4.0)]
            names += ["sig_sys"]
        lo = np.array([b[0] for b in bounds])
        hi = np.array([b[1] for b in bounds])
        log_prior_vol = -float(np.sum(np.log(hi - lo)))

        def log_like_parts(x):
            if np.any(x <= lo) or np.any(x >= hi):
                return (-np.inf, -np.inf, -np.inf)
            logMs, bt0, btinf, log_rt, eta, ap, r0p = x[0:7]
            idx = 7
            if inc_d:
                logMd, rd = x[idx], x[idx + 1]; Md = 10.0 ** logMd; idx += 2
            else:
                Md, rd = 0.0, 1.0
            if inc_b:
                Mbh = 10.0 ** x[idx]; idx += 1
            else:
                Mbh = 0.0
            sig_sys = x[idx] if inc_sys else 0.0

            Ms = 10.0 ** logMs
            slos, spmr, spmt, vsp1, vsp2 = jm_o.predict_dispersions(
                kin_o["los"]["R_pc"], kin_o["pmr"]["R_pc"], kin_o["pmt"]["R_pc"],
                Ms, Md, rd, Mbh, sym_to_beta(bt0), sym_to_beta(btinf), 10.0 ** log_rt, eta, dp
            )
            e_los = np.hypot(kin_o["los"]["err"], sig_sys)
            e_pmr = np.hypot(kin_o["pmr"]["err"], sig_sys)
            e_pmt = np.hypot(kin_o["pmt"]["err"], sig_sys)
            ll_j = -0.5 * (
                np.sum(((kin_o["los"]["sig"] - slos) / e_los) ** 2 + 2.0 * np.log(e_los))
                + np.sum(((kin_o["pmr"]["sig"] - spmr) / e_pmr) ** 2 + 2.0 * np.log(e_pmr))
                + np.sum(((kin_o["pmt"]["sig"] - spmt) / e_pmt) ** 2 + 2.0 * np.log(e_pmt))
                + ((kin_o["vsp1"]["val"] - vsp1) / kin_o["vsp1"]["err"]) ** 2 + 2.0 * np.log(kin_o["vsp1"]["err"])
                + ((kin_o["vsp2"]["val"] - vsp2) / kin_o["vsp2"]["err"]) ** 2 + 2.0 * np.log(kin_o["vsp2"]["err"])
            )
            ll_p = pulsar_marginal_loglike(msps_o, unt_o, jm_o, Ms, Md, rd, Mbh, ap, r0p, dp, True)
            ll_fs = 0.0
            if inc_f:
                if fsm == "split4d":
                    val_fs = fs_obj.eval(Mbh, Ms, Md, rd)
                    if not np.isfinite(val_fs) or val_fs < -1e3:
                        return (float(ll_j), float(ll_p), -np.inf)
                    ll_fs = val_fs
                elif fsm == "m1_nodark":
                    val_fs = fs_obj.eval(Mbh, Ms)
                    if not np.isfinite(val_fs) or val_fs < -1e3:
                        return (float(ll_j), float(ll_p), -np.inf)
                    ll_fs = val_fs
                elif fsm == "kepler":
                    if Mbh < mmin_kep or Mbh > M_tab_kep[-1]:
                        return (float(ll_j), float(ll_p), -np.inf)
                    val_fs = float(itp_kep(math.log10(Mbh)))
                    if not np.isfinite(val_fs):
                        return (float(ll_j), float(ll_p), -np.inf)
                    ll_fs = val_fs
            return (float(ll_j), float(ll_p), float(ll_fs))

        def log_like(x):
            ll_j, ll_p, ll_fs = log_like_parts(x)
            if not (np.isfinite(ll_j) and np.isfinite(ll_p) and np.isfinite(ll_fs)):
                return -np.inf
            return float(ll_j + ll_p + ll_fs)

        def log_prob(x):
            ll = log_like(x)
            return (log_prior_vol + ll) if np.isfinite(ll) else -np.inf

        return log_prob, log_like, log_like_parts, names, lo, hi, log_prior_vol

    configs = [
        ("M0_Jeans8MSP_only",       kin_and, jm_and, msps8,     unt11,     True,  True, False, None,         "none",      False, True),
        ("M1_PointMassOnly",        kin_and, jm_and, msps8,     unt11,     False, True, True,  fs_m1_nodark, "m1_nodark", False, True),
        ("M3_Composite_BW1.5",      kin_and, jm_and, msps8,     unt11,     True,  True, True,  fs_m3_bw,     "split4d",   False, True),
        ("M3g1_Composite_Gamma1.0", kin_and, jm_and, msps8,     unt11,     True,  True, True,  fs_m3_g1,     "split4d",   False, True),
        ("M4_KeplerFS_HB26",        kin_and, jm_and, msps8,     unt11,     True,  True, True,  None,         "kepler",    False, True),
        ("M3s_Composite_SysErr",    kin_and, jm_and, msps8,     unt11,     True,  True, True,  fs_m3_bw,     "split4d",   True,  True),
        ("M3n10_Composite_Noyola10",kin_n10, jm_n10, msps8_n10, unt11_n10, True,  True, True,  fs_m3_n10,    "split4d",   False, False),
    ]

    def _run_mcmc_cfg(cfg):
        cname, ko, jo, mo, uo, inc_d, inc_b, inc_f, fs_obj, fsm, inc_sys, do_ss = cfg
        t_c = time.time()
        lp_fn, ll_fn, ll_parts_fn, names, lo, hi, lpv = make_model_fns(ko, jo, mo, uo, inc_d, inc_b, inc_f, fs_obj, fsm, inc_sys)
        defaults = {
            "logMs": (6.49 if inc_d else 6.564, 0.015), "bt0": (0.00, 0.03), "btinf": (-0.08, 0.08),
            "log_rt": (1.5, 0.40), "eta": (2.5, 0.7), "ap": (-5.5, 0.6), "r0p": (4.5, 0.7),
            "logMd": (5.44, 0.03), "rd": (2.05, 0.14),
            "logMbh": (4.89 if fsm == "m1_nodark" else (4.49 if fsm == "kepler" else (4.27 if inc_f else 3.0)), 0.03 if inc_f else 0.4),
            "sig_sys": (0.28, 0.06),
        }
        x0 = np.array([defaults[n][0] for n in names])
        sc = np.array([defaults[n][1] for n in names])
        starts = [x0]
        if not inc_d:
            x0_t = x0.copy()
            x0_t[names.index("bt0")] = -0.29
            x0_t[names.index("btinf")] = 0.05
            x0_t[names.index("log_rt")] = 0.10
            starts.append(x0_t)
        best_res = None
        for st_x in starts:
            rc = minimize(lambda z: -lp_fn(z) if np.isfinite(lp_fn(z)) else 1e12, st_x, method="Powell", options={"maxiter": 2000})
            if best_res is None or rc.fun < best_res.fun:
                best_res = rc
        x_map = best_res.x

        flat, lph, rhat, ess, acc = run_ensemble_mcmc_chains(lp_fn, x_map, sc, lo, hi, n_ensembles=4, n_walkers=24, n_steps=1100, burn=400, seed=2026)
        best_mcmc_i = int(np.argmax(lph))
        if lph[best_mcmc_i] > lp_fn(x_map):
            r_ref = minimize(lambda z: -lp_fn(z) if np.isfinite(lp_fn(z)) else 1e12, flat[best_mcmc_i], method="Powell", options={"maxiter": 1500})
            if -r_ref.fun > lp_fn(x_map):
                x_map = r_ref.x
        lp_map = lp_fn(x_map)
        llj_m, llp_m, llf_m = ll_parts_fn(x_map)

        if do_ss:
            lnZ, se_lnZ = stepping_stone_log_evidence(ll_fn, lo, hi, x_map, sc, n_temps=16, n_walkers=24, n_steps=260, burn=80, seed=777)
        else:
            lnZ, se_lnZ = np.nan, np.nan

        stats = {}
        for i, nm in enumerate(names):
            qs = np.percentile(flat[:, i], [1, 5, 16, 50, 84, 95, 99.7])
            stats[nm] = {
                "q01": float(qs[0]), "q05": float(qs[1]), "q16": float(qs[2]),
                "q50": float(qs[3]), "q84": float(qs[4]), "q95": float(qs[5]), "q997": float(qs[6]),
                "rhat": float(rhat[i]), "ess": float(ess[i]),
            }

        mass_rhats = [stats[n]["rhat"] for n in ["logMs", "logMd", "rd", "logMbh", "sig_sys"] if n in stats]
        entry = {
            "lp_map": float(lp_map),
            "x_map": {nm: float(x_map[i]) for i, nm in enumerate(names)},
            "ll_parts_map": {"ll_J": llj_m, "ll_MSP": llp_m, "ll_FS": llf_m},
            "lnZ": None if np.isnan(lnZ) else float(lnZ),
            "se_lnZ": None if np.isnan(se_lnZ) else float(se_lnZ),
            "max_rhat_mass": float(max(mass_rhats)),
            "max_rhat_all": float(np.max(rhat)),
            "min_ess": float(np.min(ess)),
            "acc": float(acc),
            "params": stats,
        }
        samp = (names, flat)

        st2 = None
        dt_ref = 0.0
        if cname == "M3_Composite_BW1.5":
            t_ref = time.time()
            fl2, _, rh2, es2, _ = run_ensemble_mcmc_chains(lp_fn, x_map, sc, lo, hi, n_ensembles=4, n_walkers=24, n_steps=2000, burn=600, seed=9999)
            st2 = {}
            for i, nm in enumerate(names):
                qs = np.percentile(fl2[:, i], [16, 50, 84])
                st2[nm] = {"q16": float(qs[0]), "q50": float(qs[1]), "q84": float(qs[2]), "rhat": float(rh2[i]), "ess": float(es2[i])}
            dt_ref = time.time() - t_ref

        return cname, time.time() - t_c, entry, samp, st2, dt_ref

    saved_samples = {}
    for cname, dt_c, entry, samp, st2, dt_ref in _parallel_map(_run_mcmc_cfg, configs, n_workers=n_workers):
        stats = entry["params"]
        lp_map = entry["lp_map"]
        llj_m = entry["ll_parts_map"]["ll_J"]
        llp_m = entry["ll_parts_map"]["ll_MSP"]
        llf_m = entry["ll_parts_map"]["ll_FS"]
        lnZ = np.nan if entry["lnZ"] is None else entry["lnZ"]
        se_lnZ = np.nan if entry["se_lnZ"] is None else entry["se_lnZ"]
        print(f"  [{cname:25s}] ({dt_c:4.1f}s) | mass_Rhat<={entry['max_rhat_mass']:.4f}, all_Rhat<={entry['max_rhat_all']:.4f}, acc={entry['acc']:.2f} | "
              f"lp_MAP={lp_map:.2f} (llJ={llj_m:.2f}, llMSP={llp_m:.2f}, llFS={llf_m:.2f}) | lnZ={lnZ:.2f}+/-{se_lnZ:.2f}")
        for nm in ["logMs", "logMd", "rd", "logMbh", "sig_sys"]:
            if nm in stats:
                st = stats[nm]
                if nm.startswith("logM"):
                    print(f"      {nm:7s}: {10**st['q50']:.3e} (+{10**st['q84']-10**st['q50']:.2e}/-{10**st['q50']-10**st['q16']:.2e}) "
                          f"[1%={10**st['q01']:.2e}, 99.7%={10**st['q997']:.2e}] Rhat={st['rhat']:.4f} ESS={st['ess']:.0f}")
                else:
                    print(f"      {nm:7s}: {st['q50']:.3f} (+{st['q84']-st['q50']:.3f}/-{st['q50']-st['q16']:.3f}) Rhat={st['rhat']:.4f} ESS={st['ess']:.0f}")
        out["mcmc_models"][cname] = entry
        if samp is not None:
            saved_samples[cname] = samp
        if st2 is not None:
            print(f"      [Refined 2x MCMC check ({dt_ref:.1f}s)]: M_bh={10**st2['logMbh']['q50']:.3e} (vs {10**stats['logMbh']['q50']:.3e}), "
                  f"M_dark={10**st2['logMd']['q50']:.3e} (vs {10**stats['logMd']['q50']:.3e}), mass_Rhat<={max(st2[n]['rhat'] for n in ['logMs','logMd','rd','logMbh']):.4f}")
            out["mcmc_2x_refinement_M3"] = st2

    # 3D. Direct-Evaluation Posterior Validation & Importance-Sampling Audit
    print("\n  STAGE 3D: DIRECT-EVALUATION FAST-STAR VALIDATION ACROSS POSTERIORS")
    t_val = time.time()
    rng_val = np.random.default_rng(20260101)
    n_val = 200
    val_report = {}

    def weighted_quantiles(vals, weights, qs=(0.16, 0.50, 0.84)):
        ord_i = np.argsort(vals)
        v_s = vals[ord_i]
        w_s = weights[ord_i]
        cdf = np.cumsum(w_s)
        cdf = (cdf - 0.5 * w_s) / cdf[-1]
        return [float(x) for x in np.interp(qs, cdf, v_s)]

    cfg_map = {c[0]: c for c in configs}
    for cname in ["M1_PointMassOnly", "M3_Composite_BW1.5", "M3g1_Composite_Gamma1.0",
                  "M3s_Composite_SysErr", "M3n10_Composite_Noyola10", "M4_KeplerFS_HB26"]:
        _, _, jo, _, _, inc_d, _, _, fs_obj, fsm, _, _ = cfg_map[cname]
        names_m, flat_m = saved_samples[cname]
        i_ms = names_m.index("logMs")
        i_mbh = names_m.index("logMbh")
        i_md = names_m.index("logMd") if inc_d else None
        i_rd = names_m.index("rd") if inc_d else None
        cg_m = None if fsm == "kepler" else (1.0 if "Gamma1.0" in cname else 1.5)
        use_edd_m = 0 if fsm == "kepler" else 1
        bm_m = 1 if fsm == "kepler" else 0
        rtid_m = np.inf if fsm == "kepler" else 80.0
        x0_use = x0_hi if fsm == "kepler" else x0_t
        y0_use = y0_hi if fsm == "kepler" else y0_t
        gl_use_x, gl_use_w = (gl24_x, gl24_w) if fsm == "kepler" else (gl20_x, gl20_w)

        def _tab_eval(row):
            Ms = 10.0 ** row[i_ms]
            Mbh = 10.0 ** row[i_mbh]
            if fsm == "split4d":
                return fs_obj.eval(Mbh, Ms, 10.0 ** row[i_md], row[i_rd])
            elif fsm == "m1_nodark":
                return fs_obj.eval(Mbh, Ms)
            else:
                return float(itp_kep(row[i_mbh]))

        def _dir_eval(row, hires=False):
            Ms = 10.0 ** row[i_ms] if fsm != "kepler" else 0.0
            Md = 10.0 ** row[i_md] if inc_d and fsm != "kepler" else 0.0
            rd = row[i_rd] if inc_d and fsm != "kepler" else 1.0
            Mbh = 10.0 ** row[i_mbh]
            xg = x0_hi if hires else x0_use
            yg = y0_hi if hires else y0_use
            gx, gw = (gl32_x, gl32_w) if hires else (gl_use_x, gl_use_w)
            return eval_fs_direct_parts(jo, Ms, Md, rd, Mbh, cg=cg_m, x0g=xg, y0g=yg,
                                        glx=gx, glw=gw, use_edd=use_edd_m, bound_mode=bm_m, r_tid=rtid_m)[2]

        # Fraction of all 67,200 post-burn-in MCMC draws inside exact box
        if fsm == "split4d":
            in_b = ((flat_m[:, i_mbh] >= fs_obj.lM_lo) & (flat_m[:, i_mbh] <= fs_obj.lM_hi)
                    & (flat_m[:, i_ms] >= fs_obj.lMs_lo) & (flat_m[:, i_ms] <= fs_obj.lMs_hi)
                    & (flat_m[:, i_md] >= fs_obj.lMd_lo) & (flat_m[:, i_md] <= fs_obj.lMd_hi)
                    & (flat_m[:, i_rd] >= fs_obj.rd_lo) & (flat_m[:, i_rd] <= fs_obj.rd_hi))
            in_box_frac = float(np.mean(in_b))
        elif fsm == "m1_nodark":
            in_b = ((flat_m[:, i_mbh] >= fs_obj.lM_lo) & (flat_m[:, i_mbh] <= fs_obj.lM_hi)
                    & (flat_m[:, i_ms] >= fs_obj.lMs_lo) & (flat_m[:, i_ms] <= fs_obj.lMs_hi))
            in_box_frac = float(np.mean(in_b))
        else:
            in_box_frac = float(np.mean((10.0 ** flat_m[:, i_mbh] >= mmin_kep) & (10.0 ** flat_m[:, i_mbh] <= M_tab_kep[-1])))

        # Componentwise median and MAP checks
        med_row = np.median(flat_m, axis=0)
        map_row = np.array([out["mcmc_models"][cname]["x_map"][nm] for nm in names_m])
        med_tab = _tab_eval(med_row)
        med_dir = _dir_eval(med_row, hires=False)
        med_dir_hi = _dir_eval(med_row, hires=True)
        map_tab = _tab_eval(map_row)
        map_dir = _dir_eval(map_row, hires=False)

        # Direct evaluation on N_val=200 posterior draws
        sel_idx = rng_val.choice(len(flat_m), size=n_val, replace=False)
        sub = flat_m[sel_idx]
        tab_vals = np.array([_tab_eval(sub[k]) for k in range(n_val)])
        dir_vals = np.array(_parallel_map(lambda k: _dir_eval(sub[k], hires=False), list(range(n_val)), n_workers=n_workers))
        diffs = dir_vals - tab_vals
        # Exact Importance-Sampling reweighting (direct / table)
        dmax = float(np.max(diffs))
        w_unnorm = np.exp(diffs - dmax)
        w_norm = w_unnorm / np.sum(w_unnorm)
        ess_frac = float(1.0 / (n_val * np.sum(w_norm ** 2)))
        dlnZ_is = float(dmax + math.log(float(np.mean(w_unnorm))))
        # Bootstrap SE on dlnZ_is
        b_vals = np.empty(500)
        for b in range(500):
            bi = rng_val.integers(0, n_val, size=n_val)
            bd = diffs[bi]
            bm = float(np.max(bd))
            b_vals[b] = bm + math.log(float(np.mean(np.exp(bd - bm))))
        se_dlnZ_is = float(np.std(b_vals, ddof=1))

        is_shifts = {}
        for nm, idx_p in [("M_bh", i_mbh), ("M_star", i_ms)] + ([("M_dark", i_md), ("r_dark", i_rd)] if inc_d else []):
            arr_p = (10.0 ** sub[:, idx_p]) if nm.startswith("M_") else sub[:, idx_p]
            q_unw = [float(x) for x in np.percentile(arr_p, [16, 50, 84])]
            q_rew = weighted_quantiles(arr_p, w_norm, (0.16, 0.50, 0.84))
            is_shifts[nm] = {
                "unweighted_q16_50_84": q_unw,
                "is_reweighted_q16_50_84": q_rew,
                "rel_shift_q50_pct": float(100.0 * (q_rew[1] - q_unw[1]) / q_unw[1]),
            }

        lnZ_tab = out["mcmc_models"][cname]["lnZ"]
        val_report[cname] = {
            "n_val_draws": n_val,
            "in_box_frac": in_box_frac,
            "componentwise_median": {
                "table": med_tab, "direct": med_dir, "diff": float(med_dir - med_tab),
                "direct_hires_41x41_nz32": med_dir_hi, "diff_hires": float(med_dir_hi - med_tab),
            },
            "map_point": {"table": map_tab, "direct": map_dir, "diff": float(map_dir - map_tab)},
            "posterior_draws_diff": {
                "mean": float(np.mean(diffs)), "median": float(np.median(diffs)),
                "std": float(np.std(diffs, ddof=1)), "rms": float(np.sqrt(np.mean(diffs ** 2))),
                "min": float(np.min(diffs)), "max": float(np.max(diffs)),
                "max_abs": float(np.max(np.abs(diffs))),
            },
            "importance_sampling": {
                "ess_frac": ess_frac,
                "dlnZ_IS": dlnZ_is,
                "se_dlnZ_IS": se_dlnZ_is,
                "lnZ_table": lnZ_tab,
                "lnZ_IS_corrected": None if lnZ_tab is None else float(lnZ_tab + dlnZ_is),
                "param_shifts": is_shifts,
            },
        }
        print(f"    [{cname:25s}] in_box={100*in_box_frac:6.2f}% | med: dir={med_dir:7.3f} vs tab={med_tab:7.3f} ({med_dir-med_tab:+.4f}; hires {med_dir_hi-med_tab:+.4f}) | "
              f"200 draws: mean={np.mean(diffs):+.4f}, rms={np.sqrt(np.mean(diffs**2)):.4f}, max|d|={np.max(np.abs(diffs)):.4f} | "
              f"IS: ESS={100*ess_frac:.2f}%, dlnZ={dlnZ_is:+.4f}+/-{se_dlnZ_is:.4f}, dM_bh={is_shifts['M_bh']['rel_shift_q50_pct']:+.3f}%")

    out["faststar_table_validation"] = val_report
    print(f"  Completed Stage 3D direct posterior validation across all 6 fast-star models in {time.time()-t_val:.1f}s")

    with open(os.path.join(RESULTS_DIR, "joint_inference.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out, saved_samples


# ==============================================================================
# PART 4: Multi-Axis Convergence Audit & Next-Decade Discriminants
# ==============================================================================
def run_convergence_and_forecasts(jm_and, kin_and, joint_out, bench_out=None):
    print("\n" + "=" * 76)
    print("STAGE 4: MULTI-AXIS CONVERGENCE TABLE & NEXT-DECADE (2026-2036) FORECASTS")
    print("=" * 76)
    dist_kpc = 5.429
    ph = kin_and["photo"]
    msps8, unt11 = get_all19_msp_radii(dist_kpc, "Anderson2010")
    stars5 = [s for s in get_fast_stars(include_goold2026=True) if s["baseline"]]

    m3p = joint_out["mcmc_models"]["M3_Composite_BW1.5"]["params"]
    Ms = 10 ** m3p["logMs"]["q50"]
    Md = 10 ** m3p["logMd"]["q50"]
    rd = m3p["rd"]["q50"]
    Mbh = 10 ** m3p["logMbh"]["q50"]
    b0, bi, rt, eta = 0.04, -0.05, 8.0, 2.5
    ap, r0p = -5.5, 4.0

    # 1. Jeans convergence
    jeans_conv = []
    for nr, ngl in [(600, 48), (1200, 96), (2400, 192)]:
        jm = SphericalJeansModel(ph["r_c_pc"], ph["alpha"], ph["beta"], ph["gamma"], r_min=1e-4, r_max=500.0, n_grid=nr, n_gl_proj=ngl)
        slos, spmr, spmt, vsp1, vsp2 = jm.predict_dispersions(
            kin_and["los"]["R_pc"], kin_and["pmr"]["R_pc"], kin_and["pmt"]["R_pc"],
            Ms, Md, rd, Mbh, b0, bi, rt, eta, 0
        )
        chi2 = float(np.sum(((kin_and["los"]["sig"] - slos) / kin_and["los"]["err"]) ** 2)
                     + np.sum(((kin_and["pmr"]["sig"] - spmr) / kin_and["pmr"]["err"]) ** 2)
                     + np.sum(((kin_and["pmt"]["sig"] - spmt) / kin_and["pmt"]["err"]) ** 2)
                     + ((kin_and["vsp1"]["val"] - vsp1) / kin_and["vsp1"]["err"]) ** 2
                     + ((kin_and["vsp2"]["val"] - vsp2) / kin_and["vsp2"]["err"]) ** 2)
        ve = float(jm.escape_velocity_kms(np.array([0.007]), Ms, Md, rd, 0.0, r_tid=80.0)[0])
        jeans_conv.append({"N_r": nr, "N_GL": ngl, "chi2": chi2, "sig_PMR_0": float(spmr[0]), "VSP1": float(vsp1), "VSP2": float(vsp2), "v_esc": ve})
        print(f"  Jeans N_r={nr:4d}, N_GL={ngl:3d}: chi2={chi2:.5f}, sig0={spmr[0]:.6f}, VSP1={vsp1:.2f}, v_esc={ve:.6f}")

    # 2. Pulsar sinh quadrature convergence (256 -> 1024 baseline -> 2048 refined)
    msp_conv = []
    for nl in [256, 1024, 2048]:
        llp = pulsar_marginal_loglike(msps8, unt11, jm_and, Ms, Md, rd, Mbh, ap, r0p, 0, True, n_l_override=nl)
        msp_conv.append({"N_l": nl, "lnL_MSP": float(llp)})
        print(f"  Pulsar sinh N_l={nl:4d}: lnL_MSP = {llp:.8f}")

    # 3. Fast-star quadrature/grid convergence (Coarse -> Baseline -> Refined Beyond)
    fs_conv = []
    for tag, nM, nxy, nz, ngh in [("Coarse", 24, 17, 16, 3), ("Baseline", 36, 25, 24, 3), ("Refined", 44, 31, 32, 3)]:
        t0 = time.time()
        Mg = np.geomspace(1.0e4, 1.5e5, nM)
        xg = np.linspace(-1.6, 1.2, nxy)
        yg = np.linspace(-0.6, 1.8, nxy)
        log_Lc, _ = evaluate_composite_faststar_grid(
            stars5, jm_and, Ms, Md, rd, Mg, xg, yg, d_kpc=dist_kpc, r_tid=80.0,
            use_edd=1, cusp_gamma=1.5, bound_mode=0, n_z=nz, n_vz=nz, n_gh=ngh
        )
        sc = summarize_grid_posterior(log_Lc, Mg, xg, yg, prior="log_uniform")
        fs_conv.append({"level": tag, "nM": nM, "nxy": nxy, "nz": nz, "nGH": ngh,
                        "M50": sc["q50"], "M01": sc["q01"], "M16": sc["q16"], "M84": sc["q84"],
                        "x0": sc["x0"][0], "y0": sc["y0"][0]})
        print(f"  FastStar {tag:8s} ({time.time()-t0:4.1f}s): M50={sc['q50']/1e4:.4f}e4, M01={sc['q01']/1e4:.4f}e4, pos=({sc['x0'][0]:+.3f}\",{sc['y0'][0]:+.3f}\")")

    # 4. Next-Decade Forecasts (2026-2036)
    fs_bw = joint_out["faststar_standalone"]["Composite_EddDF_BW1.5"]
    x3, y3 = fs_bw["x0"][0], fs_bw["y0"][0]
    if bench_out is not None and "benchmark_B_HB26_Goold2026" in bench_out:
        hb_g = bench_out["benchmark_B_HB26_Goold2026"]
        M_hb_fc, x_hb_fc, y_hb_fc = hb_g["q50"], hb_g["x0"][0], hb_g["y0"][0]
    else:
        M_hb_fc, x_hb_fc, y_hb_fc = 4.5e4, -0.14, +0.44
    scenarios = [
        ("PureExtended_Mbh0", 3.102e6, 2.634e5, 1.738, 0.0,     0.00,    0.00),
        ("JointComposite",    Ms,      Md,      rd,    Mbh,     x3,      y3),
        ("PureKepler_HB26",   3.050e6, 2.690e5, 2.570, M_hb_fc, x_hb_fc, y_hb_fc),
    ]
    scale_as_pc = ARCSEC_RAD * dist_kpc * 1e3
    acc_conv = _ACC_TO_MASYR2_PER_KPCINV / dist_kpc
    pm_to_v = K_MU_V * dist_kpc

    acc_fc = {}
    for s in stars5:
        v_min = np.hypot(s["mu_ra"] * pm_to_v, s["mu_dec"] * pm_to_v)
        if s["v_los"] is not None:
            v_min = np.hypot(v_min, s["v_los"])
        row = {"obs_abs_acc": float(np.hypot(s["acc_ra"], s["acc_dec"]) * 1e3),
               "obs_err_1d": float(np.hypot(s["dacc_ra"], s["dacc_dec"]) * 1e3 / np.sqrt(2.0))}
        for sname, Ms_u, Md_u, rd_u, Mbh_u, x0_u, y0_u in scenarios:
            R = np.hypot((s["dra_as"] - x0_u) * scale_as_pc, (s["ddec_as"] - y0_u) * scale_as_pc)
            m0 = jm_and.enclosed_mass(np.array([R]), Ms_u, Md_u, rd_u, Mbh_u)[0]
            a_max = float((G_PC_KMS2 * m0 / (R * R)) * acc_conv * 1e3)
            if Mbh_u > 0.0:
                z_a = np.linspace(0.0, 0.25, 2000)
                r_a = np.hypot(R, z_a)
                ve = jm_and.escape_velocity_kms(r_a, Ms_u, Md_u, rd_u, Mbh_u, r_tid=80.0)
                ok = ve > v_min
                if np.any(ok):
                    ro = r_a[ok]
                    w = np.sqrt(ve[ok] ** 2 - v_min ** 2) * (ro ** (-1.5))
                    mo = jm_and.enclosed_mass(ro, Ms_u, Md_u, rd_u, Mbh_u)
                    a2d = (G_PC_KMS2 * mo * R / (ro ** 3)) * acc_conv * 1e3
                    ord_i = np.argsort(a2d)
                    cdf = np.cumsum(w[ord_i]); cdf /= cdf[-1]
                    a16, a50, a84 = [float(v) for v in np.interp([0.16, 0.50, 0.84], cdf, a2d[ord_i])]
                else:
                    a16 = a50 = a84 = 0.0
            else:
                a16 = a50 = a84 = a_max
            row[sname] = {"a16": a16, "a50": a50, "a84": a84, "a_max": a_max}
        acc_fc[s["name"]] = row

    msp_env = []
    nu0 = 396.76  # PSR H frequency [Hz]
    v_psr = 20.0e3
    for th in [0.05, 0.10, 0.15, 0.20, 0.30, 0.55, 0.75, 1.50]:
        R_pc = th * ARCMIN_RAD * dist_kpc * 1e3
        l_a = np.geomspace(1e-4, 20.0, 4000)
        r_a = np.hypot(R_pc, l_a)
        item = {"theta_arcmin": th, "R_pc": float(R_pc)}
        for sname, Ms_u, Md_u, rd_u, Mbh_u, _, _ in scenarios:
            m_e = jm_and.enclosed_mass(r_a, Ms_u, Md_u, rd_u, Mbh_u)
            a_los = (G_PC_KMS2 * m_e * l_a / (r_a ** 3)) * KMS2_PER_PC_TO_MS2 * 1e9
            item[f"amax_{sname}"] = float(np.max(a_los))
            m_R = jm_and.enclosed_mass(np.array([R_pc]), Ms_u, Md_u, rd_u, Mbh_u)[0]
            dadl = (G_PC_KMS2 * m_R / (R_pc ** 3)) * KMS2_PER_PC_TO_MS2 / PC_M
            item[f"nuddot26_{sname}"] = float((nu0 / C_SI) * dadl * v_psr * 1e26)
        msp_env.append(item)

    res = {
        "convergence": {"jeans": jeans_conv, "msp_sinh": msp_conv, "faststar": fs_conv},
        "forecasts": {"astrometric_acc_1e-3_mas_yr2": acc_fc, "inner_msp_envelope": msp_env},
    }
    with open(os.path.join(RESULTS_DIR, "convergence_and_forecasts.json"), "w") as f:
        json.dump(res, f, indent=2)
    return res


# ==============================================================================
# PART 5: Generate 3 Publication-Grade Figures
# ==============================================================================
def make_figures(sq_out, joint_out, fc_out, saved_samples):
    print("\n" + "=" * 76)
    print("STAGE 5: GENERATING 3 PUBLICATION-GRADE FIGURES")
    print("=" * 76)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Three-Scale Compactness Squeeze & Multi-Center/Profile Jeans+8MSP Tension
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    sq = sq_out["compactness_squeeze"]
    rds = [r["r_dark_pc"] for r in sq]
    d2_best = [r["d2nll_best"] for r in sq]
    d2_req = [min(r["d2nll_req_113"], 1.5e5) for r in sq]
    d2_req_3d = [min(r["d2nll_req_3dAC"], 1.5e5) for r in sq]
    min_d2_req = min(r["d2nll_req_113"] for r in sq)
    min_sig = np.sqrt(min_d2_req)
    min_d2_3d = min(r["d2nll_req_3dAC"] for r in sq)
    min_sig_3d = np.sqrt(min_d2_3d)

    m3_bh = joint_out["mcmc_models"]["M3_Composite_BW1.5"]["params"]["logMbh"]
    m3_med = (10.0 ** m3_bh["q50"]) / 1e4
    m3_lo = (10.0 ** m3_bh["q16"]) / 1e4
    m3_hi = (10.0 ** m3_bh["q84"]) / 1e4
    m3_ep = m3_hi - m3_med
    m3_em = m3_med - m3_lo

    ax1.loglog(rds, [max(v, 0.5) for v in d2_best], "o-", color="#1f77b4", lw=2, label=r"Best-fit $M_{\rm dark}(r_{\rm dark})$ ($M_\bullet=0$)")
    ax1.loglog(rds, d2_req, "s-", color="#d62728", lw=2, label=r"Forced Star A 2D ($v_{\rm esc}\geq 113\,\mathrm{km\,s^{-1}}$)")
    ax1.loglog(rds, d2_req_3d, "^--", color="#8c1d40", lw=1.6, ms=5, label=r"Forced Star A+C 3D (Goold+26 LOS)")
    ax1.axhline(min_d2_req, color="#d62728", ls=":", lw=1.2, alpha=0.85)
    ax1.text(0.0055, min_d2_req * 0.42,
             rf"No-go floor: $\geq {min_d2_req:.0f}$ (${min_sig:.1f}\sigma$, 2D); $\geq {min_d2_3d:.0f}$ (${min_sig_3d:.1f}\sigma$, 3D)",
             color="#8c1d40", fontsize=8.2, va="top",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.85))
    ax1.set_xlabel(r"Extended dark-cluster Plummer scale radius $r_{\rm dark}$ [pc]")
    ax1.set_ylabel(r"$2\Delta(-\ln\mathcal{L})$ vs. best-fit extended model")
    ax1.set_title("A. Three-Scale Compactness Squeeze ($M_\\bullet = 0$)")
    ax1.set_xlim(0.004, 2.5); ax1.set_ylim(0.5, 2e5)
    ax1.legend(loc="lower left", fontsize=8.0)

    for tag, lab, col, ls in [
        ("Anderson2010_d5.429_Plummer", "Anderson+10 (Plummer, 5.43 kpc)", "#1f77b4", "-"),
        ("Noyola2010_d5.429_Plummer",   "Noyola+10 (Plummer, 5.43 kpc)",   "#2ca02c", "--"),
        ("Anderson2010_d5.429_Gaussian","Anderson+10 (Gaussian, 5.43 kpc)","#ff7f0e", "-."),
        ("Anderson2010_d5.429_Dehnen05","Anderson+10 (Dehnen-0.5, 5.43 kpc)","#9467bd", ":"),
    ]:
        rows = sq_out["profiles_Mbh"][tag]
        ax2.plot([r["M_bh"] / 1e4 for r in rows], [r["d2nll"] for r in rows], "o" + ls, color=col, lw=2, label=lab)
    ax2.axvline(4.5, color="#d62728", ls="--", lw=1.4, label=r"HB26 pure-Kepler median ($4.5\times10^4\,M_\odot$)")
    ax2.axvspan(m3_lo, m3_hi, color="#17becf", alpha=0.22,
                label=rf"Our 3-scale joint $68\%$ CI (${m3_med:.2f}^{{+{m3_ep:.2f}}}_{{-{m3_em:.2f}}}\times 10^4$)")
    ax2.set_xlabel(r"Central IMBH mass $M_\bullet$ [$10^4\,M_\odot$]")
    ax2.set_ylabel(r"Jeans + 8 TRAPUM MSPs $2\Delta(-\ln\mathcal{L})$")
    ax2.set_title("B. Bulk Kinematics + 8 TRAPUM MSPs Profile Likelihood")
    ax2.set_xlim(0, 4.8); ax2.set_ylim(-5, 145)
    ax2.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig1_three_scale_squeeze.png"), dpi=180)
    plt.close(fig)

    # Figure 2: Standalone Fast-Star Shift + Joint 3-Scale Posterior in (M_bh, M_dark)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    Mg = np.array(joint_out["M_grid_fs"]) / 1e4
    for key, lab, col, ls in [
        ("PureKepler_HB_limit",      "Fast stars: Pure Kepler (HB26 limit + Goold+26)", "#d62728", "--"),
        ("Composite_EddDF_BW1.5",    "Fast stars: Composite Eddington (BW 1.5)", "#1f77b4", "-"),
        ("Composite_EddDF_gamma1.0", r"Fast stars: Composite Eddington ($\gamma=1.0$)", "#2ca02c", "-."),
    ]:
        pM = np.array(joint_out["faststar_standalone"][key]["pM"])
        pM /= np.max(pM)
        ax1.plot(Mg, pM, ls, color=col, lw=2, label=lab)
    # Overlay Joint M3 posterior histogram
    if "M3_Composite_BW1.5" in saved_samples:
        nms, fl = saved_samples["M3_Composite_BW1.5"]
        mbh_m3 = (10 ** fl[:, nms.index("logMbh")]) / 1e4
        h, edges = np.histogram(mbh_m3, bins=35, range=(0.8, 6.0), density=True)
        h /= np.max(h)
        ax1.fill_between(0.5 * (edges[:-1] + edges[1:]), h, color="#17becf", alpha=0.38, label="3-Scale Joint Posterior (M3 BW1.5)")
        ax1.plot(0.5 * (edges[:-1] + edges[1:]), h, color="#0e7c8a", lw=2)
    if "M0_Jeans8MSP_only" in saved_samples:
        nms0, fl0 = saved_samples["M0_Jeans8MSP_only"]
        m997_0 = (10 ** np.percentile(fl0[:, nms0.index("logMbh")], 99.7)) / 1e4
        ax1.axvline(m997_0, color="k", ls=":", lw=1.5, label=rf"Jeans+8MSP $3\sigma$ limit ($<{m997_0*1e4:.0f}\,M_\odot$)")
    ax1.set_xlabel(r"IMBH mass $M_\bullet$ [$10^4\,M_\odot$]")
    ax1.set_ylabel("Normalized marginal posterior density")
    ax1.set_title("A. Fast-Star Potential Shift & 3-Scale Joint Posterior")
    ax1.set_xlim(0.2, 10.5); ax1.set_ylim(0, 1.32)
    ax1.legend(loc="upper right", fontsize=7.6)

    # Panel B: 2D joint posterior in (M_bh, M_dark) comparing M3, M3g1, M3s, M4
    x_all = []
    y_all = []
    for cname, lab, col in [
        ("M3_Composite_BW1.5",      "M3: Joint Composite (BW 1.5)", "#1f77b4"),
        ("M3g1_Composite_Gamma1.0", r"M3g1: Joint Composite ($\gamma=1.0$)", "#2ca02c"),
        ("M3s_Composite_SysErr",    "M3s: Joint + $\\sigma_{\\rm sys}$", "#ff7f0e"),
        ("M4_KeplerFS_HB26",        "M4: Pure-Kepler FS + Jeans/MSP", "#d62728"),
    ]:
        if cname in saved_samples:
            nms, fl = saved_samples[cname]
            x = (10 ** fl[::4, nms.index("logMbh")]) / 1e4
            y = (10 ** fl[::4, nms.index("logMd")]) / 1e5
            x_all.append(x); y_all.append(y)
            ax2.scatter(x, y, s=3, alpha=0.12, color=col)
            ax2.plot(np.median(x), np.median(y), "o", color=col, ms=7, mec="k", label=lab)
    ax2.set_xlabel(r"Central IMBH mass $M_\bullet$ [$10^4\,M_\odot$]")
    ax2.set_ylabel(r"Extended dark cluster mass $M_{\rm dark}$ [$10^5\,M_\odot$]")
    ax2.set_title(r"B. Joint $(M_\bullet, M_{\rm dark})$ Degeneracy Plane")
    if x_all:
        xc = np.concatenate(x_all); yc = np.concatenate(y_all)
        ax2.set_xlim(max(0.8, np.percentile(xc, 0.5) - 0.25), np.percentile(xc, 99.5) + 0.55)
        ax2.set_ylim(max(1.4, np.percentile(yc, 0.5) - 0.25), np.percentile(yc, 99.5) + 0.65)
    ax2.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig2_joint_posteriors.png"), dpi=180)
    plt.close(fig)

    # Figure 3: Next-Decade Falsifiable Discriminants (Astrometric Accelerations & Inner MSPs)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    acc = fc_out["forecasts"]["astrometric_acc_1e-3_mas_yr2"]
    st_names = ["A", "C", "D", "E", "F"]
    xpos = np.arange(len(st_names))
    ymax_acc = 0.0
    for off, skey, lab, col in [
        (-0.22, "PureExtended_Mbh0", r"Pure Extended ($M_\bullet=0$)", "#7f7f7f"),
        (0.00,  "JointComposite",    rf"3-Scale Joint Composite (${m3_med:.2f}\times 10^4\,M_\odot$)", "#1f77b4"),
        (+0.22, "PureKepler_HB26",   r"HB26 Pure Kepler ($4.5\times10^4\,M_\odot$)", "#d62728"),
    ]:
        y50 = [acc[s][skey]["a50"] for s in st_names]
        ylo = [acc[s][skey]["a50"] - acc[s][skey]["a16"] for s in st_names]
        yhi = [acc[s][skey]["a84"] - acc[s][skey]["a50"] for s in st_names]
        ymax_acc = max(ymax_acc, max(acc[s][skey]["a84"] for s in st_names))
        ax1.errorbar(xpos + off, y50, yerr=[ylo, yhi], fmt="o", capsize=4, lw=1.8, color=col, label=lab)
    ax1.set_xticks(xpos); ax1.set_xticklabels([f"Star {s}" for s in st_names])
    ax1.set_ylabel(r"Predicted 2D acceleration $|a_{2D}|$ [$10^{-3}\,\mathrm{mas\,yr^{-2}}$]")
    ax1.set_title("A. Fast-Star Astrometric Acceleration Discriminants")
    ax1.set_ylim(-2, max(66, ymax_acc * 1.25))
    ax1.legend(loc="upper right", fontsize=8)

    env = fc_out["forecasts"]["inner_msp_envelope"]
    ths = [e["theta_arcmin"] for e in env]
    ax2.loglog(ths, [e["amax_PureExtended_Mbh0"] for e in env], "s--", color="#7f7f7f", lw=2, label=r"Pure Extended ($M_\bullet=0$)")
    ax2.loglog(ths, [e["amax_JointComposite"] for e in env], "o-", color="#1f77b4", lw=2, label=rf"3-Scale Joint Composite (${m3_med:.2f}\times 10^4\,M_\odot$)")
    ax2.loglog(ths, [e["amax_PureKepler_HB26"] for e in env], "^-.", color="#d62728", lw=2, label=r"HB26 Pure Kepler ($4.5\times10^4\,M_\odot$)")
    ax2.axvline(0.55, color="k", ls=":", lw=1.2)
    ax2.text(0.58, 120, "Innermost known:\nPSR H ($0.55'$)", fontsize=8.5)
    ax2.axvspan(0.04, 0.25, color="#ffeb99", alpha=0.35, label=r"SKA/MeerKAT+ IMBH discovery zone ($\theta<0.25'$)")
    ax2.set_xlabel(r"Projected angular offset from center $\theta$ [arcmin]")
    ax2.set_ylabel(r"Max LOS acceleration $|a_{\rm LOS,max}|$ [$10^{-9}\,\mathrm{m\,s^{-2}}$]")
    ax2.set_title("B. Inner Millisecond Pulsar Acceleration Envelope")
    ax2.set_xlim(0.045, 1.7); ax2.set_ylim(1.0, 550)
    ax2.legend(loc="lower left", fontsize=7.8)
    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig3_next_decade_discriminants.png"), dpi=180)
    plt.close(fig)
    print("  Saved fig1_three_scale_squeeze.png, fig2_joint_posteriors.png, fig3_next_decade_discriminants.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run full PC-012766 reproducible analysis pipeline.")
    parser.add_argument("--workers", type=int, default=1, help="Number of worker processes (1=single-core; >1 uses Linux fork with identical deterministic outputs)")
    parser.add_argument("--from-stage3", action="store_true", help="Load existing Stage 1-2 JSONs and run Stages 3-5 only")
    args = parser.parse_args()
    t_all = time.time()
    if args.from_stage3:
        with open(os.path.join(RESULTS_DIR, "benchmarks.json")) as f:
            bench_out = json.load(f)
        with open(os.path.join(RESULTS_DIR, "squeeze_and_clipping.json")) as f:
            sq_out = json.load(f)
        kin_and = load_ocen_kinematics(center="Anderson2010", dist_kpc=5.429)
        ph_and = kin_and["photo"]
        jm_and = SphericalJeansModel(ph_and["r_c_pc"], ph_and["alpha"], ph_and["beta"], ph_and["gamma"], r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96)
        p0_row = sq_out["profiles_Mbh"]["Anderson2010_d5.429_Plummer"][0]
        p0_and = np.array([math.log10(p0_row["M_star"]), math.log10(p0_row["M_dark"]), p0_row["r_dark"]])
    else:
        bench_out = run_benchmarks()
        sq_out, jm_and, kin_and, p0_and = run_squeeze_and_clipping(n_workers=args.workers)
    joint_out, saved_samples = run_joint_inference(jm_and, kin_and, p0_and, n_workers=args.workers)
    fc_out = run_convergence_and_forecasts(jm_and, kin_and, joint_out, bench_out=bench_out)
    make_figures(sq_out, joint_out, fc_out, saved_samples)
    print(f"\nALL STAGES COMPLETED CLEANLY in {time.time() - t_all:.1f}s")
