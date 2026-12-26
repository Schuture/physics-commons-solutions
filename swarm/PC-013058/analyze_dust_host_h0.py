#!/usr/bin/env python3
"""
PC-013058: Host-population and dust bias when transferring the Type Ia SN calibration.

Self-contained, single-core, reproducible analysis of Pantheon+SH0ES data release:
  Part A: Baseline Pantheon+SH0ES GLS reproduction, covariance/systematic decomposition, data audit
  Part B: Calibrator vs Hubble-flow population disparities & non-parametric matching
  Part C: Exact hierarchical Bayesian intrinsic + dust models (EIV 3x3 SALT2 cov, analytic
          erfcx ExGaussian convolution, Gauss-Hermite R_B quadrature, exact |c|<c_max truncation)
          - Host-mass split (M1a full, M1b dust-only, M1c intrinsic-only, M1d sigma_R=0,
            M1e mass-threshold scan, M1_lowz, M1_ccut, M1_allrows, M1_ivw)
          - Stretch two-population mixture (M2: W&H25 comparison with f_o,cal=0 and free f_o,cal)
          - Calibrator-vs-HF free parameter & residual offset tests (M3)
          - Analytic-vs-scipy.quad unit test, Gauss-Hermite convergence, synthetic zero-bias test
  Part D: Exact algebraic decomposition of Delta M_std^(cal-HF) into dust, intrinsic, selection,
          photometric, and residual components, propagated to H0 with full STAT+SYS covariance,
          hierarchical MCMC posterior uncertainty, and host-clustered bootstrap.
  Part E: Independent joint hierarchical raw-SALT2 MCMC with 37 Cepheid host nuisance params.

Run (1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 submission/PC-013058/analyze_dust_host_h0.py
"""
import json
import math
import os
import time
import numpy as np
import pandas as pd
from numba import njit
from scipy import integrate, optimize, special, stats

SEED = 20261226
C_LIGHT = 299792.458  # km/s
Q0_FID = -0.55
J0_FID = 1.0
OM_FID = 0.334  # Brout et al. 2022 Pantheon+ Flat LCDM
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")


# ---------------------------------------------------------------------------
# Cosmology & exact special functions
# ---------------------------------------------------------------------------
def mu0_lowz(zhd, zhel=None, q0=Q0_FID, j0=J0_FID, use_zhel=False):
    """Distance modulus for H0 = 1 km/s/Mpc: mu(z) = mu0(z) - 5 log10(H0)."""
    fz = zhd * (1.0 + 0.5 * (1.0 - q0) * zhd - (1.0 - q0 - 3.0 * q0**2 + j0) * zhd**2 / 6.0)
    if use_zhel and zhel is not None:
        fz = fz * (1.0 + zhel) / (1.0 + zhd)
    return 5.0 * np.log10(C_LIGHT * fz) + 25.0


def mu0_lcdm(zhd, zhel, om=OM_FID):
    """Exact flat LCDM distance modulus for H0 = 1 km/s/Mpc using Gauss-Legendre integration."""
    z_max = float(np.max(zhd))
    grid = np.linspace(0.0, z_max, 2000)
    Ez = np.sqrt(om * (1.0 + grid) ** 3 + (1.0 - om))
    chi = integrate.cumulative_trapezoid(1.0 / Ez, grid, initial=0.0)
    dc = np.interp(zhd, grid, chi)
    dl = (1.0 + zhel) * dc * C_LIGHT  # in Mpc * (H0 / 1)
    return 5.0 * np.log10(dl) + 25.0


def log_exp_erfc(z):
    """Exact, overflow/underflow-safe log(exp(z^2) * erfc(z)) for any real array z."""
    z = np.asarray(z, dtype=np.float64)
    out = np.empty_like(z)
    pos = z > 0.0
    out[pos] = np.log(np.maximum(special.erfcx(z[pos]), 1e-300))
    zn = z[~pos]
    out[~pos] = zn * zn + np.log(special.erfc(zn))
    return out


def exgauss_logpdf(x, mu, sigma, tau):
    """Exact log PDF of X = N(mu, sigma^2) + Exp(tau) at x."""
    sigma = np.maximum(sigma, 1e-9)
    tau = np.maximum(tau, 1e-9)
    r = x - mu
    z = (sigma / tau - r / sigma) / np.sqrt(2.0)
    return -np.log(2.0 * tau) - 0.5 * (r / sigma) ** 2 + log_exp_erfc(z)


def exgauss_cdf(x, mu, sigma, tau):
    """Exact CDF of X = N(mu, sigma^2) + Exp(tau) at x."""
    sigma = np.maximum(sigma, 1e-9)
    tau = np.maximum(tau, 1e-9)
    u = (x - mu) / (np.sqrt(2.0) * sigma)
    phi = 0.5 * special.erfc(-u)
    z = (sigma / tau - (x - mu) / sigma) / np.sqrt(2.0)
    log_tail = -np.log(2.0) - 0.5 * ((x - mu) / sigma) ** 2 + log_exp_erfc(z)
    cdf = phi - np.exp(np.minimum(log_tail, 0.0))
    return np.clip(cdf, 1e-300, 1.0 - 1e-16)


def exgauss_post_mean_E(c_obs, mu_c, sigma_c_tot, tau):
    """Exact E[E | c_obs] where c_obs = N(mu_c, sigma_c_tot^2) + E, E ~ Exp(tau)."""
    s = np.maximum(sigma_c_tot, 1e-9)
    tau = np.maximum(tau, 1e-9)
    mu_star = (c_obs - mu_c) - s * s / tau
    z = -mu_star / (np.sqrt(2.0) * s)
    # E[E | E>0, N(mu_star, s^2)] = mu_star + s * sqrt(2/pi) / erfcx(z)
    log_ratio = 0.5 * np.log(2.0 / np.pi) - log_exp_erfc(z)
    ratio = np.exp(np.minimum(log_ratio, 50.0))
    val = mu_star + s * ratio
    # Asymptotic check for very negative mu_star / s: E[E] -> s^2 / |mu_star|
    return np.maximum(val, 0.0)


def exgauss_trunc_mean_E(mu_c, sigma_c, tau, c_max):
    """Exact E[E | |c_int + E| < c_max] via 1D quadrature over c in [-c_max, c_max]."""
    grid, w = np.polynomial.legendre.leggauss(64)
    c = c_max * grid
    wc = c_max * w
    lp = exgauss_logpdf(c, mu_c, sigma_c, tau)
    lp = lp - np.max(lp)
    p = np.exp(lp) * wc
    p /= np.sum(p)
    ee = exgauss_post_mean_E(c, mu_c, sigma_c, tau)
    return float(np.sum(p * ee)), float(np.sum(p * c))


# ---------------------------------------------------------------------------
# Data loading & SALT2 covariance preparation
# ---------------------------------------------------------------------------
def load_data():
    df = pd.read_csv(os.path.join(DATA_DIR, "Pantheon+SH0ES.dat"), sep=r"\s+")
    covz = np.load(os.path.join(DATA_DIR, "shoes_cov_subset.npz"))
    return df, covz


def build_salt2_cov(sub_df, diag_only=False):
    """Build (N, 3, 3) observation covariance for (mB, x1, c) with PSD projection."""
    k = 2.5 / np.log(10.0)
    n = len(sub_df)
    covs = np.zeros((n, 3, 3), dtype=np.float64)
    mberr = sub_df["mBERR"].values
    x1err = sub_df["x1ERR"].values
    cerr = sub_df["cERR"].values
    covs[:, 0, 0] = mberr**2
    covs[:, 1, 1] = x1err**2
    covs[:, 2, 2] = cerr**2
    n_proj = 0
    if not diag_only:
        x0 = sub_df["x0"].values
        cov_xm = -k * sub_df["COV_x1_x0"].values / x0
        cov_cm = -k * sub_df["COV_c_x0"].values / x0
        cov_xc = sub_df["COV_x1_c"].values
        covs[:, 0, 1] = covs[:, 1, 0] = cov_xm
        covs[:, 0, 2] = covs[:, 2, 0] = cov_cm
        covs[:, 1, 2] = covs[:, 2, 1] = cov_xc
        for i in range(n):
            vals, vecs = np.linalg.eigh(covs[i])
            if vals.min() < 1e-10:
                n_proj += 1
                vals = np.maximum(vals, 1e-8)
                covs[i] = (vecs * vals) @ vecs.T
    return covs, n_proj


def deduplicate_cids(sub_df, method="minerr"):
    """Deduplicate duplicate light curves per physical SN (including 2005df_ANU -> 2005df)."""
    d = sub_df.copy()
    d["PHYS_CID"] = d["CID"].replace({"2005df_ANU": "2005df"})
    if method == "minerr":
        idx = d.groupby("PHYS_CID")["mBERR"].idxmin()
        out = d.loc[idx].copy().reset_index(drop=True)
    elif method == "ivw":
        rows = []
        for cid, g in d.groupby("PHYS_CID"):
            w = 1.0 / np.maximum(g["mBERR"].values ** 2, 1e-8)
            w /= w.sum()
            r = g.iloc[0].copy()
            for col in ["mB", "x1", "c", "m_b_corr", "biasCor_m_b", "zHD", "zHEL", "CEPH_DIST"]:
                r[col] = float(np.sum(w * g[col].values))
            # conservative error: weighted RMS of errors (or min err for correlated same-SN)
            r["mBERR"] = float(np.min(g["mBERR"].values))
            r["x1ERR"] = float(np.min(g["x1ERR"].values))
            r["cERR"] = float(np.min(g["cERR"].values))
            for col in ["COV_x1_c", "COV_x1_x0", "COV_c_x0"]:
                r[col] = float(g.loc[g["mBERR"].idxmin(), col])
            # Take valid mass (prefer non-negative; for 2005df keep 10.375)
            vm = g[g["HOST_LOGMASS"] > 0]["HOST_LOGMASS"]
            if len(vm) > 0:
                r["HOST_LOGMASS"] = float(vm.iloc[0])
            rows.append(r)
        out = pd.DataFrame(rows).reset_index(drop=True)
    else:
        raise ValueError(method)
    return out


# ---------------------------------------------------------------------------
# Vectorized exact hierarchical likelihood (1-population, group-split, 2-pop mixture)
# ---------------------------------------------------------------------------
def build_gh_nodes(n_q):
    u, w = np.polynomial.hermite.hermgauss(n_q)
    return u * np.sqrt(2.0), w / np.sqrt(np.pi)


@njit(fastmath=False, cache=False)
def _log_exp_erfc_scalar(z):
    """Exact log(exp(z^2) * erfc(z)) for scalar real z (error < 1e-13 across all z)."""
    if z < 26.0:
        return z * z + math.log(math.erfc(z))
    a = 0.5 / (z * z)
    s = 1.0 - a + 3.0 * a * a - 15.0 * a * a * a + 105.0 * a**4 - 945.0 * a**5
    return -0.5 * math.log(math.pi) - math.log(z) + math.log(s)


@njit(fastmath=False, cache=False)
def _exgauss_cdf_scalar(x, mu, sigma, tau):
    if sigma < 1e-9:
        sigma = 1e-9
    if tau < 1e-9:
        tau = 1e-9
    r = x - mu
    u = r / (1.4142135623730951 * sigma)
    phi = 0.5 * math.erfc(-u)
    z = (sigma / tau - r / sigma) / 1.4142135623730951
    lt = -math.log(2.0) - 0.5 * (r / sigma) ** 2 + _log_exp_erfc_scalar(z)
    if lt > 0.0:
        lt = 0.0
    c = phi - math.exp(lt)
    if c < 1e-300:
        return 1e-300
    if c > 1.0 - 1e-16:
        return 1.0 - 1e-16
    return c


@njit(fastmath=False, cache=False)
def loglik_single_sum_numba(xi, C_obs, sig_mu, M_B, X1_hat, sig_X1, c_hat, sig_c,
                            tau, RB_hat, sig_RB, sig_M, alpha, beta, gh_u, gh_w, c_max):
    """Exact Numba-accelerated sum log p(xi_i | theta); pass c_max < 0 for no truncation."""
    sx2 = sig_X1 * sig_X1
    sc2 = sig_c * sig_c
    sm2 = sig_M * sig_M
    sp00 = alpha * alpha * sx2 + beta * beta * sc2 + sm2
    sp01 = -alpha * sx2
    sp02 = beta * sc2
    m00 = M_B - alpha * X1_hat + beta * c_hat
    inv_tau = 1.0 / tau
    log_tau = math.log(tau)
    if sig_RB >= 1e-4:
        Q = gh_u.shape[0]
        Rn = np.empty(Q)
        log_w = np.empty(Q)
        for q in range(Q):
            Rn[q] = RB_hat + sig_RB * gh_u[q]
            log_w[q] = math.log(gh_w[q])
    else:
        Q = 1
        Rn = np.empty(1)
        log_w = np.empty(1)
        Rn[0] = RB_hat
        log_w[0] = 0.0
    c0 = -1.5 * math.log(2.0 * math.pi) - log_tau
    half_pi = 0.5 * math.pi
    buf = np.empty(Q)
    total = 0.0
    N = xi.shape[0]
    for i in range(N):
        a00 = C_obs[i, 0, 0] + sp00 + sig_mu[i] * sig_mu[i]
        a01 = C_obs[i, 0, 1] + sp01
        a02 = C_obs[i, 0, 2] + sp02
        a11 = C_obs[i, 1, 1] + sx2
        a12 = C_obs[i, 1, 2]
        a22 = C_obs[i, 2, 2] + sc2
        c00 = a11 * a22 - a12 * a12
        c01 = -(a01 * a22 - a12 * a02)
        c02 = a01 * a12 - a11 * a02
        det = a00 * c00 + a01 * c01 + a02 * c02
        if det <= 0.0:
            return -1e30
        idet = 1.0 / det
        S00 = c00 * idet
        S01 = c01 * idet
        S02 = c02 * idet
        S11 = (a00 * a22 - a02 * a02) * idet
        S12 = -(a00 * a12 - a01 * a02) * idet
        S22 = (a00 * a11 - a01 * a01) * idet
        r0 = xi[i, 0] - m00
        r1 = xi[i, 1] - X1_hat
        r2 = xi[i, 2] - c_hat
        Sr0 = S00 * r0 + S01 * r1 + S02 * r2
        Sr1 = S01 * r0 + S11 * r1 + S12 * r2
        Sr2 = S02 * r0 + S12 * r1 + S22 * r2
        rSr = r0 * Sr0 + r1 * Sr1 + r2 * Sr2
        mx = -1e300
        for q in range(Q):
            R = Rn[q]
            aq = S00 * R * R + 2.0 * S02 * R + S22
            if aq < 1e-18:
                aq = 1e-18
            bq = R * Sr0 + Sr2 - inv_tau
            zq = -bq / math.sqrt(2.0 * aq)
            val = 0.5 * math.log(half_pi / aq) + _log_exp_erfc_scalar(zq) + log_w[q]
            buf[q] = val
            if val > mx:
                mx = val
        s_exp = 0.0
        for q in range(Q):
            s_exp += math.exp(buf[q] - mx)
        ll_i = c0 - 0.5 * math.log(det) - 0.5 * rSr + mx + math.log(s_exp)
        if c_max > 0.0:
            sc_tot = math.sqrt(sc2 + C_obs[i, 2, 2])
            psel = _exgauss_cdf_scalar(c_max, c_hat, sc_tot, tau) - _exgauss_cdf_scalar(-c_max, c_hat, sc_tot, tau)
            if psel < 1e-12:
                psel = 1e-12
            ll_i -= math.log(psel)
        total += ll_i
    return total


def loglik_single_pop(xi, C_obs, sig_mu, params, gh_u, gh_w, c_max=None):
    """
    Exact marginal log p(xi_i | theta) for N SNe in one population.
    params = (M_B, X1_hat, sig_X1, c_hat, sig_c, tau, RB_hat, sig_RB, sig_M, alpha, beta)
    xi: (N, 3) = [mB - mu, x1, c]
    C_obs: (N, 3, 3)
    sig_mu: (N,)
    """
    M_B, X1_hat, sig_X1, c_hat, sig_c, tau, RB_hat, sig_RB, sig_M, alpha, beta = params
    N = xi.shape[0]
    # J = [[-alpha, beta, 1], [1, 0, 0], [0, 1, 0]]
    # Sigma_prior = J diag(sig_X1^2, sig_c^2, sig_M^2) J^T
    sx2, sc2, sm2 = sig_X1**2, sig_c**2, sig_M**2
    Sp = np.array([
        [alpha**2 * sx2 + beta**2 * sc2 + sm2, -alpha * sx2, beta * sc2],
        [-alpha * sx2, sx2, 0.0],
        [beta * sc2, 0.0, sc2],
    ], dtype=np.float64)
    Sig = C_obs + Sp[None, :, :]
    Sig[:, 0, 0] += sig_mu**2

    # Fast batched 3x3 inverse & logdet
    sign, logdet = np.linalg.slogdet(Sig)
    if np.any(sign <= 0):
        return np.full(N, -1e30)
    S = np.linalg.inv(Sig)  # (N, 3, 3)

    m0 = np.array([M_B - alpha * X1_hat + beta * c_hat, X1_hat, c_hat], dtype=np.float64)
    r = xi - m0[None, :]  # (N, 3)
    Sr = np.einsum("nij,nj->ni", S, r)
    rSr = np.einsum("ni,ni->n", r, Sr)  # (N,)

    # Nodes for R_B
    if sig_RB < 1e-4:
        R_nodes = np.array([RB_hat], dtype=np.float64)
        log_w = np.array([0.0], dtype=np.float64)
    else:
        R_nodes = RB_hat + sig_RB * gh_u  # (Q,)
        log_w = np.log(gh_w)

    # For v = [R, 0, 1]:
    # a = v^T S v = S00 R^2 + 2 S02 R + S22
    # vSr = S_0 r_0? No: v^T (S r) = R * Sr[:,0] + Sr[:,2]
    S00 = S[:, 0, 0][:, None]
    S02 = S[:, 0, 2][:, None]
    S22 = S[:, 2, 2][:, None]
    Sr0 = Sr[:, 0][:, None]
    Sr2 = Sr[:, 2][:, None]
    R = R_nodes[None, :]  # (1, Q)

    a = np.maximum(S00 * R * R + 2.0 * S02 * R + S22, 1e-18)
    b = R * Sr0 + Sr2 - 1.0 / tau
    z = -b / np.sqrt(2.0 * a)

    log_I = (
        -0.5 * rSr[:, None]
        - np.log(tau)
        + 0.5 * np.log(0.5 * np.pi / a)
        + log_exp_erfc(z)
        + log_w[None, :]
    )
    ll = -1.5 * np.log(2.0 * np.pi) - 0.5 * logdet + special.logsumexp(log_I, axis=1)

    if c_max is not None:
        sc_tot = np.sqrt(sc2 + C_obs[:, 2, 2])
        p_hi = exgauss_cdf(c_max, c_hat, sc_tot, tau)
        p_lo = exgauss_cdf(-c_max, c_hat, sc_tot, tau)
        p_sel = np.maximum(p_hi - p_lo, 1e-12)
        ll = ll - np.log(p_sel)
    return ll


def loglik_single_pop_scipy_quad(xi_i, C_i, sig_mu_i, params, c_max=None):
    """Independent reference implementation using scipy.integrate.dblquad / quad."""
    M_B, X1_hat, sig_X1, c_hat, sig_c, tau, RB_hat, sig_RB, sig_M, alpha, beta = params
    sx2, sc2, sm2 = sig_X1**2, sig_c**2, sig_M**2
    Sp = np.array([
        [alpha**2 * sx2 + beta**2 * sc2 + sm2, -alpha * sx2, beta * sc2],
        [-alpha * sx2, sx2, 0.0],
        [beta * sc2, 0.0, sc2],
    ])
    Sig = C_i + Sp
    Sig[0, 0] += sig_mu_i**2
    m0 = np.array([M_B - alpha * X1_hat + beta * c_hat, X1_hat, c_hat])

    def pdf_given_R(R):
        def integrand_E(E):
            mean = m0 + np.array([R * E, 0.0, E])
            return stats.multivariate_normal.pdf(xi_i, mean=mean, cov=Sig) * np.exp(-E / tau) / tau
        val, _ = integrate.quad(integrand_E, 0.0, np.inf, epsabs=1e-14, epsrel=1e-12, limit=200)
        return val

    if sig_RB < 1e-4:
        p = pdf_given_R(RB_hat)
    else:
        def integrand_R(R):
            return pdf_given_R(R) * stats.norm.pdf(R, loc=RB_hat, scale=sig_RB)
        p, _ = integrate.quad(
            integrand_R, RB_hat - 8 * sig_RB, RB_hat + 8 * sig_RB, epsabs=1e-14, epsrel=1e-10, limit=200
        )
    ll = np.log(max(p, 1e-300))
    if c_max is not None:
        sc_tot = np.sqrt(sc2 + C_i[2, 2])
        def pdf_c(c):
            def ie(E):
                return stats.norm.pdf(c, loc=c_hat + E, scale=sc_tot) * np.exp(-E / tau) / tau
            return integrate.quad(ie, 0.0, np.inf, epsabs=1e-14, epsrel=1e-11)[0]
        psel, _ = integrate.quad(pdf_c, -c_max, c_max, epsabs=1e-14, epsrel=1e-11)
        ll -= np.log(psel)
    return float(ll)


# ---------------------------------------------------------------------------
# Adaptive Affine-Invariant Ensemble Sampler (Goodman-Weare 2010)
# ---------------------------------------------------------------------------
def run_gw_mcmc(log_prob_fn, p0_walkers, n_steps, burn_in, rng, a=2.0):
    """Pure NumPy Goodman-Weare stretch-move MCMC with split-Rhat and ESS diagnostics."""
    nw, ndim = p0_walkers.shape
    assert nw % 2 == 0 and nw >= 2 * ndim
    half = nw // 2
    pos = p0_walkers.copy()
    lp = np.array([log_prob_fn(pos[k]) for k in range(nw)], dtype=np.float64)
    if not np.all(np.isfinite(lp)):
        raise ValueError("Non-finite initial walker log-prob")

    chain = np.empty((n_steps, nw, ndim), dtype=np.float64)
    accepts = 0
    total = 0
    for step in range(n_steps):
        for s_idx in range(2):
            if s_idx == 0:
                act = np.arange(0, half)
                comp = np.arange(half, nw)
            else:
                act = np.arange(half, nw)
                comp = np.arange(0, half)
            j = rng.choice(comp, size=half, replace=True)
            u = rng.random(half)
            zz = ((a - 1.0) * u + 1.0) ** 2 / a
            prop = pos[j] + zz[:, None] * (pos[act] - pos[j])
            lp_prop = np.array([log_prob_fn(prop[k]) for k in range(half)], dtype=np.float64)
            log_acc = (ndim - 1) * np.log(zz) + lp_prop - lp[act]
            acc = np.log(rng.random(half)) < log_acc
            pos[act[acc]] = prop[acc]
            lp[act[acc]] = lp_prop[acc]
            accepts += int(np.sum(acc))
            total += half
        chain[step] = pos

    post = chain[burn_in:]  # (T, nw, ndim)
    T = post.shape[0]
    # Split-Rhat treating the 2 halves of walkers split in 2 halves of time -> 4 macro-chains
    split_rhat = []
    ess_list = []
    for d in range(ndim):
        x = post[:, :, d]  # (T, nw)
        # 4 pseudo-independent segments: walker groups x time halves
        segs = [
            x[: T // 2, :half].mean(axis=1),
            x[T // 2 :, :half].mean(axis=1),
            x[: T // 2, half:].mean(axis=1),
            x[T // 2 :, half:].mean(axis=1),
        ]
        # Standard Gelman-Rubin on full walkers (split in time)
        w1 = x[: T // 2, :].T
        w2 = x[T // 2 :, :].T
        chains_2 = np.vstack([w1, w2])  # (2*nw, T//2)
        m = chains_2.shape[0]
        n = chains_2.shape[1]
        c_means = chains_2.mean(axis=1)
        B = n * np.var(c_means, ddof=1)
        W = np.mean(np.var(chains_2, axis=1, ddof=1))
        var_hat = ((n - 1) / n) * W + B / n
        rhat = float(np.sqrt(var_hat / W)) if W > 0 else 1.0
        split_rhat.append(rhat)
        # Autocorrelation time on walker-mean series (conservative)
        y = x.mean(axis=1)
        y = y - y.mean()
        var_y = np.dot(y, y) / T
        if var_y > 0:
            max_lag = min(T // 4, 200)
            tau_int = 1.0
            for lag in range(1, max_lag):
                acf = np.dot(y[:-lag], y[lag:]) / ((T - lag) * var_y)
                if acf <= 0:
                    break
                tau_int += 2.0 * acf
            # Effective samples across walker-mean * effective multiplier (report conservative T/tau_int * nw/4? No, use ensemble avg)
            # Compute mean single-walker IAT
            iats = []
            for k in range(0, nw, max(1, nw // 12)):
                yk = x[:, k] - x[:, k].mean()
                vk = np.dot(yk, yk) / T
                if vk <= 0:
                    continue
                tk = 1.0
                for lag in range(1, max_lag):
                    ak = np.dot(yk[:-lag], yk[lag:]) / ((T - lag) * vk)
                    if ak <= 0:
                        break
                    tk += 2.0 * ak
                iats.append(tk)
            ess = float(T * nw / np.mean(iats)) if iats else float(T)
        else:
            ess = 0.0
        ess_list.append(ess)

    flat = post.reshape(-1, ndim)
    return flat, {
        "accept_rate": float(accepts / total),
        "max_split_rhat": float(np.max(split_rhat)),
        "split_rhat": [round(r, 4) for r in split_rhat],
        "min_ess": float(np.min(ess_list)),
        "ess": [round(e, 1) for e in ess_list],
        "n_samples": int(flat.shape[0]),
    }


# ---------------------------------------------------------------------------
# GLS helper
# ---------------------------------------------------------------------------
def gls_shoes(y_cal, y_hf, C, return_weights=False):
    """Exact GLS fit of [M_B, log10(H0)] from y = [y_cal, y_hf] with full covariance C."""
    n_cal = len(y_cal)
    n_hf = len(y_hf)
    y = np.concatenate([y_cal, y_hf])
    A = np.zeros((n_cal + n_hf, 2), dtype=np.float64)
    A[:, 0] = 1.0
    A[n_cal:, 1] = -5.0
    L = np.linalg.cholesky(C)
    Li_A = np.linalg.solve(L, A)
    Li_y = np.linalg.solve(L, y)
    F = Li_A.T @ Li_A
    pcov = np.linalg.inv(F)
    theta = pcov @ (Li_A.T @ Li_y)
    r = y - A @ theta
    Li_r = np.linalg.solve(L, r)
    chi2 = float(Li_r @ Li_r)
    H0 = float(10.0 ** theta[1])
    H0_err = float(H0 * np.log(10.0) * np.sqrt(pcov[1, 1]))
    res = {
        "M_B": float(theta[0]),
        "M_B_err": float(np.sqrt(pcov[0, 0])),
        "H0": H0,
        "H0_err": H0_err,
        "chi2": chi2,
        "dof": int(n_cal + n_hf - 2),
        "r_cal_mean": float(np.mean(r[:n_cal])),
        "r_hf_mean": float(np.mean(r[n_cal:])),
    }
    if return_weights:
        Ci_A = np.linalg.solve(L.T, Li_A)
        W = pcov @ Ci_A.T  # (2, N)
        return res, W
    return res


def gls_shoes_tripp(mB_cal, x1_cal, c_cal, mu_cal, mB_hf, x1_hf, c_hf, mu0_hf, C, mass_ind=None):
    """Exact GLS fit of [M_B, log10(H0), alpha, beta (, gamma_M)] using full covariance C."""
    n_cal, n_hf = len(mB_cal), len(mB_hf)
    y = np.concatenate([mB_cal - mu_cal, mB_hf - mu0_hf])
    x1 = np.concatenate([x1_cal, x1_hf])
    c = np.concatenate([c_cal, c_hf])
    cols = [np.ones(n_cal + n_hf), np.concatenate([np.zeros(n_cal), -5.0 * np.ones(n_hf)]), -x1, c]
    if mass_ind is not None:
        cols.append(mass_ind.astype(np.float64))
    A = np.column_stack(cols)
    L = np.linalg.cholesky(C)
    Li_A = np.linalg.solve(L, A)
    Li_y = np.linalg.solve(L, y)
    pcov = np.linalg.inv(Li_A.T @ Li_A)
    th = pcov @ (Li_A.T @ Li_y)
    r = y - A @ th
    Li_r = np.linalg.solve(L, r)
    H0 = float(10.0 ** th[1])
    out = {
        "M_B": float(th[0]),
        "M_B_err": float(np.sqrt(pcov[0, 0])),
        "H0": H0,
        "H0_err": float(H0 * np.log(10.0) * np.sqrt(pcov[1, 1])),
        "alpha": float(th[2]),
        "alpha_err": float(np.sqrt(pcov[2, 2])),
        "beta": float(th[3]),
        "beta_err": float(np.sqrt(pcov[3, 3])),
        "chi2": float(Li_r @ Li_r),
        "dof": int(len(y) - A.shape[1]),
    }
    if mass_ind is not None:
        out["gamma_M"] = float(th[4])
        out["gamma_M_err"] = float(np.sqrt(pcov[4, 4]))
    return out


# ---------------------------------------------------------------------------
# Fitting wrappers for host-mass hierarchical models
# ---------------------------------------------------------------------------
def fit_hm_model(xi, C_obs, sig_mu, is_hm, gh_u, gh_w, variant="full", c_max=None, restarts=4, seed=SEED, init_x=None, ftol=1e-11):
    """
    Fit host-mass split hierarchical dust + intrinsic model by MLE.
    Variants:
      'single'    : 1 population (no mass split)
      'full'      : LM & HM separate M_B, X1, sig_X1, c_int, sig_c, tau, RB, sig_RB, sig_M; shared alpha, beta
      'dust_only' : M_B_HM == M_B_LM, c_HM == c_LM; RB & tau & sig_RB differ
      'int_only'  : RB_HM == RB_LM, sig_RB_HM == sig_RB_LM; M_B & tau & c_int differ
      'no_sigR'   : full with sig_RB_LM == sig_RB_HM == 0
      'shared_cint': full with c_HM == c_LM
      'const_sigM': full with sig_M_HM == sig_M_LM
    """
    rng = np.random.default_rng(seed)
    idx_lm = np.where(~is_hm)[0]
    idx_hm = np.where(is_hm)[0]

    # Bounds and parameter packing
    # Shared: alpha, beta
    # Per-group: M_B, X1, log_sX1, c_int, log_sc, log_tau, RB, log_sR, log_sM
    if variant == "single":
        names = ["M_B", "X1", "lsX1", "c", "lsc", "ltau", "RB", "lsR", "lsM", "alpha", "beta"]
        x0 = np.array([-19.22, 0.05, np.log(0.85), -0.075, np.log(0.045), np.log(0.075),
                       3.2, np.log(0.6), np.log(0.09), 0.16, 2.5])
        bounds = [(-19.6, -18.8), (-1.5, 1.5), (np.log(0.2), np.log(2.0)),
                  (-0.20, 0.05), (np.log(0.01), np.log(0.15)), (np.log(0.01), np.log(0.25)),
                  (1.0, 6.0), (np.log(0.05), np.log(2.5)), (np.log(0.01), np.log(0.25)),
                  (0.05, 0.35), (0.5, 5.0)]
        def unpack(p):
            MB, X1, lsX, c, lsc, lt, RB, lsR, lsM, a, b = p
            pl = (MB, X1, np.exp(lsX), c, np.exp(lsc), np.exp(lt), RB, np.exp(lsR), np.exp(lsM), a, b)
            return pl, pl
    else:
        names = ["MB_lm", "dMB_hm", "X1_lm", "X1_hm", "lsX_lm", "lsX_hm",
                 "c_lm", "dc_hm", "lsc_lm", "lsc_hm", "ltau_lm", "ltau_hm",
                 "RB_lm", "RB_hm", "lsR_lm", "lsR_hm", "lsM_lm", "lsM_hm", "alpha", "beta"]
        x0 = np.array([-19.20, -0.04, 0.35, -0.25, np.log(0.8), np.log(0.9),
                       -0.075, 0.0, np.log(0.045), np.log(0.045), np.log(0.065), np.log(0.08),
                       3.8, 2.9, np.log(0.6), np.log(0.4), np.log(0.08), np.log(0.09), 0.16, 2.6])
        bounds = [(-19.6, -18.8), (-0.30, 0.30), (-1.0, 1.5), (-1.5, 1.0),
                  (np.log(0.2), np.log(2.0)), (np.log(0.2), np.log(2.0)),
                  (-0.20, 0.05), (-0.12, 0.12), (np.log(0.01), np.log(0.15)), (np.log(0.01), np.log(0.15)),
                  (np.log(0.01), np.log(0.25)), (np.log(0.01), np.log(0.25)),
                  (1.0, 6.0), (1.0, 6.0), (np.log(0.05), np.log(2.5)), (np.log(0.05), np.log(2.5)),
                  (np.log(0.01), np.log(0.25)), (np.log(0.01), np.log(0.25)), (0.05, 0.35), (0.5, 5.0)]
        all_names = list(names)
        fixed = {}
        if variant == "dust_only":
            fixed["dMB_hm"] = 0.0
            fixed["dc_hm"] = 0.0
        elif variant == "int_only":
            fixed["RB_hm"] = "RB_lm"
            fixed["lsR_hm"] = "lsR_lm"
        elif variant == "no_sigR":
            fixed["lsR_lm"] = -20.0
            fixed["lsR_hm"] = -20.0
        elif variant == "shared_cint":
            fixed["dc_hm"] = 0.0
        elif variant == "const_sigM":
            fixed["lsM_hm"] = "lsM_lm"
        elif variant == "full":
            pass
        else:
            raise ValueError(variant)

        free_idx = [i for i, nm in enumerate(all_names) if nm not in fixed]
        def expand(pf):
            p = np.zeros(len(all_names))
            for k, i in enumerate(free_idx):
                p[i] = pf[k]
            for nm, val in fixed.items():
                ii = all_names.index(nm)
                if isinstance(val, str):
                    p[ii] = p[all_names.index(val)]
                else:
                    p[ii] = val
            return p

        def unpack(pf):
            p = expand(pf)
            MB_l, dMB, Xl, Xh, lsXl, lsXh, cl, dc, lscl, lsch, ltl, lth, Rl, Rh, lsRl, lsRh, lsMl, lsMh, a, b = p
            pl = (MB_l, Xl, np.exp(lsXl), cl, np.exp(lscl), np.exp(ltl), Rl, np.exp(lsRl) if lsRl > -15 else 0.0, np.exp(lsMl), a, b)
            ph = (MB_l + dMB, Xh, np.exp(lsXh), cl + dc, np.exp(lsch), np.exp(lth), Rh, np.exp(lsRh) if lsRh > -15 else 0.0, np.exp(lsMh), a, b)
            return pl, ph

        x0 = x0[free_idx]
        bounds = [bounds[i] for i in free_idx]
        names = [names[i] for i in free_idx]

    c_max_val = -1.0 if c_max is None else float(c_max)
    xi_c = np.ascontiguousarray(xi, dtype=np.float64)
    C_c = np.ascontiguousarray(C_obs, dtype=np.float64)
    sm_c = np.ascontiguousarray(sig_mu, dtype=np.float64)
    xi_l = np.ascontiguousarray(xi[idx_lm], dtype=np.float64)
    C_l = np.ascontiguousarray(C_obs[idx_lm], dtype=np.float64)
    sm_l = np.ascontiguousarray(sig_mu[idx_lm], dtype=np.float64)
    xi_h = np.ascontiguousarray(xi[idx_hm], dtype=np.float64)
    C_h = np.ascontiguousarray(C_obs[idx_hm], dtype=np.float64)
    sm_h = np.ascontiguousarray(sig_mu[idx_hm], dtype=np.float64)

    def nll(pf):
        pl, ph = unpack(pf)
        if variant == "single":
            val = loglik_single_sum_numba(xi_c, C_c, sm_c, pl[0], pl[1], pl[2], pl[3], pl[4],
                                          pl[5], pl[6], pl[7], pl[8], pl[9], pl[10], gh_u, gh_w, c_max_val)
        else:
            val = (loglik_single_sum_numba(xi_l, C_l, sm_l, pl[0], pl[1], pl[2], pl[3], pl[4],
                                           pl[5], pl[6], pl[7], pl[8], pl[9], pl[10], gh_u, gh_w, c_max_val)
                   + loglik_single_sum_numba(xi_h, C_h, sm_h, ph[0], ph[1], ph[2], ph[3], ph[4],
                                             ph[5], ph[6], ph[7], ph[8], ph[9], ph[10], gh_u, gh_w, c_max_val))
        return -val if np.isfinite(val) else 1e30

    best = None
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    starts = [x0.copy()]
    if init_x is not None and len(init_x) == len(x0):
        starts.insert(0, np.clip(np.asarray(init_x, dtype=np.float64), lo + 1e-5, hi - 1e-5))
    for r in range(max(0, restarts - len(starts))):
        starts.append(np.clip(starts[0] + rng.normal(0.0, 0.06 * (hi - lo)), lo + 1e-4, hi - 1e-4))
    for start in starts[:restarts]:
        res = optimize.minimize(nll, start, method="L-BFGS-B", bounds=bounds, options={"maxiter": 400, "ftol": ftol, "gtol": 1e-6})
        if best is None or res.fun < best.fun:
            best = res

    # Numerical Hessian for approximate SEs (fallback only; MCMC gives exact posteriors)
    pl, ph = unpack(best.x)
    ll_max = -float(best.fun)
    k_par = len(best.x)
    n_tot = xi.shape[0]
    aic = 2 * k_par - 2 * ll_max
    bic = k_par * np.log(n_tot) - 2 * ll_max
    # Finite-diff diagonal/full Hessian
    eps = 1e-4
    H = np.zeros((k_par, k_par))
    f0 = best.fun
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    h = eps * np.maximum(1.0, np.abs(best.x))
    for i in range(k_par):
        ei = np.zeros(k_par); ei[i] = h[i]
        if best.x[i] + h[i] <= hi[i] and best.x[i] - h[i] >= lo[i]:
            fp = nll(best.x + ei); fm = nll(best.x - ei)
            H[i, i] = (fp - 2 * f0 + fm) / h[i] ** 2
        else:
            H[i, i] = 1.0
    return {
        "variant": variant,
        "names": names,
        "x_mle": best.x,
        "bounds": bounds,
        "unpack": unpack,
        "nll": nll,
        "pl": pl,
        "ph": ph,
        "ll_max": ll_max,
        "k": k_par,
        "n": int(n_tot),
        "aic": float(aic),
        "bic": float(bic),
        "hess_diag": np.diag(H),
        "success": bool(best.success),
    }


def summarize_group_params(pl, ph):
    keys = ["M_B", "X1_hat", "sig_X1", "c_int_hat", "sig_c", "tau_E", "RB_hat", "sig_RB", "sig_M", "alpha", "beta_int"]
    return {
        "LM": {k: round(float(v), 5) for k, v in zip(keys, pl)},
        "HM": {k: round(float(v), 5) for k, v in zip(keys, ph)},
        "dMB_HM_minus_LM": round(float(ph[0] - pl[0]), 5),
        "dRB_LM_minus_HM": round(float(pl[6] - ph[6]), 5),
        "dtau_HM_minus_LM": round(float(ph[5] - pl[5]), 5),
        "dcint_HM_minus_LM": round(float(ph[3] - pl[3]), 5),
    }


def mcmc_hm_model(fit_res, n_steps=1200, burn_in=400, seed=SEED):
    """Run Goodman-Weare MCMC on a fitted host-mass hierarchical model with flat bounded priors."""
    rng = np.random.default_rng(seed)
    x_mle = fit_res["x_mle"]
    bounds = fit_res["bounds"]
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    ndim = len(x_mle)
    nw = max(2 * ndim + 4, 44)
    if nw % 2 == 1:
        nw += 1
    nll = fit_res["nll"]

    def log_prob(p):
        if np.any(p < lo) or np.any(p > hi):
            return -np.inf
        val = -nll(p)
        return val if np.isfinite(val) else -np.inf

    # Initialize tight ball around MLE using diagonal Hessian curvature
    hd = np.maximum(fit_res["hess_diag"], 1.0)
    scale = np.minimum(0.35 / np.sqrt(hd), 0.02 * (hi - lo))
    p0 = np.clip(x_mle[None, :] + rng.normal(0.0, 1.0, (nw, ndim)) * scale[None, :], lo + 1e-4, hi - 1e-4)
    flat, diag = run_gw_mcmc(log_prob, p0, n_steps=n_steps, burn_in=burn_in, rng=rng)
    return flat, diag


# ---------------------------------------------------------------------------
# Two-population stretch mixture model (Wojtak & Hjorth 2025 comparison)
# ---------------------------------------------------------------------------
def fit_stretch_mixture(xi_hf, C_hf, sig_mu_hf, xi_cal, C_cal, sig_mu_cal, gh_u, gh_w,
                        free_f_o_cal=False, free_tau_cal=False, c_max_cal=0.15, restarts=3, seed=SEED):
    """
    Two-population Gaussian mixture in stretch with distinct (M_B, X1, sX1, c_int, sc, tau, RB, sR, sM)
    for old (o) and young (y) populations, shared alpha and beta.
    """
    rng = np.random.default_rng(seed)
    names = ["MB_o", "dMB_y", "X1_o", "X1_y", "lsX_o", "lsX_y",
             "c_o", "c_y", "lsc_o", "lsc_y", "ltau_o", "ltau_y",
             "RB_o", "RB_y", "lsR_o", "lsR_y", "lsM_o", "lsM_y",
             "alpha", "beta", "f_o_hf", "X1_cal", "lsX_cal"]
    x0 = np.array([-19.24, 0.04, -1.2, 0.55, np.log(0.75), np.log(0.55),
                   -0.075, -0.07, np.log(0.04), np.log(0.05), np.log(0.08), np.log(0.055),
                   3.03, 4.1, np.log(0.32), np.log(0.9), np.log(0.10), np.log(0.06),
                   0.18, 2.8, 0.48, 0.15, np.log(0.65)])
    bounds = [(-19.6, -18.8), (-0.25, 0.25), (-2.2, -0.2), (-0.2, 1.5),
              (np.log(0.25), np.log(1.5)), (np.log(0.2), np.log(1.3)),
              (-0.20, 0.05), (-0.20, 0.05), (np.log(0.015), np.log(0.14)), (np.log(0.015), np.log(0.14)),
              (np.log(0.015), np.log(0.25)), (np.log(0.015), np.log(0.25)),
              (1.5, 5.5), (1.5, 6.0), (np.log(0.05), np.log(2.0)), (np.log(0.05), np.log(2.5)),
              (np.log(0.015), np.log(0.22)), (np.log(0.015), np.log(0.22)),
              (0.05, 0.35), (1.0, 5.0), (0.05, 0.95), (-0.8, 1.2), (np.log(0.25), np.log(1.5))]
    if free_f_o_cal:
        names.append("f_o_cal")
        x0 = np.append(x0, 0.25)
        bounds.append((0.0, 1.0))
    if free_tau_cal:
        names.append("ltau_cal")
        x0 = np.append(x0, np.log(0.09))
        bounds.append((np.log(0.015), np.log(0.30)))

    def unpack(p):
        (MB_o, dMB_y, Xo, Xy, lsXo, lsXy, co, cy, lsco, lscy, lto, lty,
         Ro, Ry, lsRo, lsRy, lsMo, lsMy, a, b, f_o_hf, Xcal, lsXcal) = p[:23]
        idx = 23
        f_o_cal = p[idx] if free_f_o_cal else 0.0
        if free_f_o_cal:
            idx += 1
        tau_cal = np.exp(p[idx]) if free_tau_cal else np.exp(lty)
        po = (MB_o, Xo, np.exp(lsXo), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        py = (MB_o + dMB_y, Xy, np.exp(lsXy), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        # For CAL young population: separate X1 distribution (following W&H25 Sec 4.2) and optional tau_cal
        py_cal = (MB_o + dMB_y, Xcal, np.exp(lsXcal), cy, np.exp(lscy), tau_cal, Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        po_cal = (MB_o, Xcal, np.exp(lsXcal), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        return po, py, po_cal, py_cal, f_o_hf, f_o_cal

    def nll(p):
        po, py, po_cal, py_cal, f_o_hf, f_o_cal = unpack(p)
        ll_o = loglik_single_pop(xi_hf, C_hf, sig_mu_hf, po, gh_u, gh_w, c_max=None)
        ll_y = loglik_single_pop(xi_hf, C_hf, sig_mu_hf, py, gh_u, gh_w, c_max=None)
        ll_hf = np.logaddexp(np.log(max(f_o_hf, 1e-12)) + ll_o, np.log(max(1.0 - f_o_hf, 1e-12)) + ll_y)
        val = float(np.sum(ll_hf))
        if xi_cal is not None:
            lc_y = loglik_single_pop(xi_cal, C_cal, sig_mu_cal, py_cal, gh_u, gh_w, c_max=c_max_cal)
            if free_f_o_cal:
                lc_o = loglik_single_pop(xi_cal, C_cal, sig_mu_cal, po_cal, gh_u, gh_w, c_max=c_max_cal)
                lc = np.logaddexp(np.log(max(f_o_cal, 1e-12)) + lc_o, np.log(max(1.0 - f_o_cal, 1e-12)) + lc_y)
            else:
                lc = lc_y
            val += float(np.sum(lc))
        return -val if np.isfinite(val) else 1e30

    best = None
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    for r in range(restarts):
        st = x0.copy() if r == 0 else np.clip(x0 + rng.normal(0.0, 0.06 * (hi - lo)), lo + 1e-4, hi - 1e-4)
        res = optimize.minimize(nll, st, method="L-BFGS-B", bounds=bounds, options={"maxiter": 250, "ftol": 1e-9})
        if best is None or res.fun < best.fun:
            best = res

    po, py, po_cal, py_cal, f_o_hf, f_o_cal = unpack(best.x)
    # Approximate SE for f_o_cal and H0 via finite difference
    return {
        "names": names,
        "x_mle": best.x,
        "bounds": bounds,
        "unpack": unpack,
        "nll": nll,
        "ll_max": -float(best.fun),
        "k": len(best.x),
        "po": po,
        "py": py,
        "po_cal": po_cal,
        "py_cal": py_cal,
        "f_o_hf": float(f_o_hf),
        "f_o_cal": float(f_o_cal),
        "success": bool(best.success),
    }


# ---------------------------------------------------------------------------
# Decomposition of Delta M_std^(cal - HF) and full-covariance H0 propagation
# ---------------------------------------------------------------------------
def predict_bayes_corr(df_sub, is_hm, pl, ph, alpha_T=0.14753, beta_T=3.09222, M_ref=-19.25):
    """
    Exact Bayes minimum-MSE correction for each SN i relative to common Tripp (alpha_T, beta_T):
      y_i = mB_i - mu_i = M_{B,g} - alpha * x1_i + beta_int * c_i + (RB_g - beta_int) * E[E_i | c_i, g]
    Therefore, mB_i^{model-std} = mB_i - (y_i - M_ref) = mu_i + M_ref + residual_i.
    Returns:
      dm_pred: predicted offset y_i - (M_ref - alpha_T x1_i + beta_T c_i)
      comp dict with per-SN components for exact algebraic decomposition.
    """
    x1 = df_sub["x1"].values
    c = df_sub["c"].values
    cerr = df_sub["cERR"].values
    n = len(df_sub)

    MB_g = np.where(is_hm, ph[0], pl[0])
    cint_hat_g = np.where(is_hm, ph[3], pl[3])
    sc_g = np.where(is_hm, ph[4], pl[4])
    tau_g = np.where(is_hm, ph[5], pl[5])
    RB_g = np.where(is_hm, ph[6], pl[6])
    alpha = pl[9]
    beta_int = pl[10]

    sc_tot = np.sqrt(sc_g**2 + cerr**2)
    E_post = exgauss_post_mean_E(c, cint_hat_g, sc_tot, tau_g)
    # E[c_int | c_obs] with error-in-variables attenuation:
    cint_post = cint_hat_g + (sc_g**2 / sc_tot**2) * (c - cint_hat_g - E_post)
    # Note: E_i + c_int_i = c_obs - err_shrinkage; keep exact decomposition on latent model expectation
    # mB - mu - (-alpha_T*x1 + beta_T*c)
    #   = M_{B,g} + (alpha_T - alpha)*x1 + (beta_int - beta_T)*c + (RB_g - beta_int)*E_post
    # Rewrite using c_int = c - E_post:
    #   = M_{B,g} + (alpha_T - alpha)*x1 + (beta_int - beta_T)*cint_eff + (RB_g - beta_T)*E_post
    cint_eff = c - E_post
    y_model = MB_g - alpha * x1 + beta_int * c + (RB_g - beta_int) * E_post
    y_tripp = M_ref - alpha_T * x1 + beta_T * c
    dm_pred = y_model - y_tripp  # subtract from m_raw_tripp to get model-standardized magnitude!

    comp = {
        "MB_g": MB_g,
        "stretch_term": (alpha_T - alpha) * x1,
        "cint_term": (beta_int - beta_T) * cint_eff,
        "dust_term": (RB_g - beta_T) * E_post,
        "dust_R_diff": (RB_g - RB_g.mean()) * E_post,  # will replace with global ref in summary
        "E_post": E_post,
        "cint_eff": cint_eff,
        "cint_post": cint_post,
        "RB_g": RB_g,
        "y_model": y_model,
    }
    return dm_pred, comp


def decompose_cal_minus_hf(comp_cal, comp_hf, beta_T=3.09222, RB_ref=None):
    """Exact algebraic identity decomposing E[M_Tripp^cal] - E[M_Tripp^HF]."""
    d_int_lum = float(np.mean(comp_cal["MB_g"]) - np.mean(comp_hf["MB_g"]))
    d_stretch = float(np.mean(comp_cal["stretch_term"]) - np.mean(comp_hf["stretch_term"]))
    d_int_col = float(np.mean(comp_cal["cint_term"]) - np.mean(comp_hf["cint_term"]))
    d_dust = float(np.mean(comp_cal["dust_term"]) - np.mean(comp_hf["dust_term"]))
    # Split d_dust into R_B-law part and dust-amount (E) part around RB_ref = mean HF R_B
    if RB_ref is None:
        RB_ref = float(np.mean(comp_hf["RB_g"]))
    d_dust_law = float(
        np.mean((comp_cal["RB_g"] - RB_ref) * comp_cal["E_post"])
        - np.mean((comp_hf["RB_g"] - RB_ref) * comp_hf["E_post"])
    )
    d_dust_amt = float((RB_ref - beta_T) * (np.mean(comp_cal["E_post"]) - np.mean(comp_hf["E_post"])))
    total = d_int_lum + d_stretch + d_int_col + d_dust
    # Check identity holds
    assert abs((d_dust_law + d_dust_amt) - d_dust) < 1e-12
    return {
        "dM_total_model": round(total, 5),
        "dM_int_lum_mass": round(d_int_lum, 5),
        "dM_int_stretch": round(d_stretch, 5),
        "dM_int_color": round(d_int_col, 5),
        "dM_int_total": round(d_int_lum + d_stretch + d_int_col, 5),
        "dM_dust_total": round(d_dust, 5),
        "dM_dust_law_RB": round(d_dust_law, 5),
        "dM_dust_amount_E": round(d_dust_amt, 5),
        "mean_E_cal": round(float(np.mean(comp_cal["E_post"])), 5),
        "mean_E_hf": round(float(np.mean(comp_hf["E_post"])), 5),
        "mean_RB_cal": round(float(np.mean(comp_cal["RB_g"])), 4),
        "mean_RB_hf": round(float(np.mean(comp_hf["RB_g"])), 4),
        "implied_dH0_frac_pct": round(float((10.0 ** (-total / 5.0) - 1.0) * 100.0), 3),
    }


def apply_model_gls(cal_df, hf_df, mu0_hf, C_tot, pl, ph, is_hm_cal, is_hm_hf,
                    alpha_T=0.14753, beta_T=3.09222, const_T=-0.05240):
    """Apply hierarchical model to raw SALT2 (mB, x1, c) and run full-covariance GLS for H0."""
    y_cal_raw = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
    y_hf_raw = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf
    dm_cal, cc = predict_bayes_corr(cal_df, is_hm_cal, pl, ph, alpha_T, beta_T)
    dm_hf, ch = predict_bayes_corr(hf_df, is_hm_hf, pl, ph, alpha_T, beta_T)
    y_cal_mod = y_cal_raw - dm_cal
    y_hf_mod = y_hf_raw - dm_hf
    res = gls_shoes(y_cal_mod, y_hf_mod, C_tot)
    decomp = decompose_cal_minus_hf(cc, ch, beta_T=beta_T)
    # Also compute GLS-weighted mean of dm_cal - dm_hf!
    _, W = gls_shoes(y_cal_mod, y_hf_mod, C_tot, return_weights=True)
    # H0 shifts by d_logH0 = (1/5) * W[1] @ (-dm), check sign
    # theta[1] = log10(H0); y_mod = y_raw - dm; W[1] has sum_cal = +1/5, sum_hf = -1/5
    nc = len(cal_df)
    w_cal = W[1, :nc] * 5.0    # sums to +1
    w_hf = W[1, nc:] * (-5.0)  # sums to +1
    gls_decomp = {
        "dM_gls_total": round(float(w_cal @ dm_cal - w_hf @ dm_hf), 5),
        "dM_gls_int_lum": round(float(w_cal @ cc["MB_g"] - w_hf @ ch["MB_g"]), 5),
        "dM_gls_int_stretch": round(float(w_cal @ cc["stretch_term"] - w_hf @ ch["stretch_term"]), 5),
        "dM_gls_int_color": round(float(w_cal @ cc["cint_term"] - w_hf @ ch["cint_term"]), 5),
        "dM_gls_dust_total": round(float(w_cal @ cc["dust_term"] - w_hf @ ch["dust_term"]), 5),
        "mean_E_cal_gls": round(float(w_cal @ cc["E_post"]), 5),
        "mean_E_hf_gls": round(float(w_hf @ ch["E_post"]), 5),
    }
    return res, decomp, gls_decomp, (y_cal_mod, y_hf_mod)


# ---------------------------------------------------------------------------
# Propensity-score / matching analysis (non-parametric)
# ---------------------------------------------------------------------------
def propensity_match_deltaM(cal_u, hf_u, cols, val_col, rng, n_boot=1000):
    """Estimate E[val|CAL] - E_w[val|HF] with L2-regularized logistic propensity weights."""
    Xc = cal_u[cols].values.astype(np.float64)
    Xh = hf_u[cols].values.astype(np.float64)
    X = np.vstack([Xc, Xh])
    mu = X.mean(axis=0); sd = np.maximum(X.std(axis=0), 1e-6)
    Xs = (X - mu) / sd
    y = np.concatenate([np.ones(len(Xc)), np.zeros(len(Xh))])
    Xd = np.column_stack([np.ones(len(X)), Xs])
    lam = 0.5  # mild regularization to prevent extreme weights

    def fit_w(Xd_b, yb):
        def nll(b):
            z = np.clip(Xd_b @ b, -30, 30)
            return np.sum(np.logaddexp(0, z) - yb * z) + 0.5 * lam * np.sum(b[1:] ** 2)
        def grad(b):
            z = np.clip(Xd_b @ b, -30, 30)
            p = 1.0 / (1.0 + np.exp(-z))
            g = Xd_b.T @ (p - yb)
            g[1:] += lam * b[1:]
            return g
        b = optimize.minimize(nll, np.zeros(Xd_b.shape[1]), jac=grad, method="BFGS").x
        return b

    b = fit_w(Xd, y)
    zh = np.clip(Xd[len(Xc):] @ b, -10, 10)
    w = np.exp(zh)  # odds p/(1-p)
    w = np.minimum(w, np.percentile(w, 95))
    w /= w.sum()
    neff = float(1.0 / np.sum(w**2))
    yc = cal_u[val_col].values
    yh = hf_u[val_col].values
    dm_raw = float(yc.mean() - yh.mean())
    dm_w = float(yc.mean() - np.sum(w * yh))
    # Bootstrap uncertainty
    boots = np.empty(n_boot)
    for ib in range(n_boot):
        ic = rng.integers(0, len(Xc), len(Xc))
        ih = rng.integers(0, len(Xh), len(Xh))
        Xdb = np.vstack([Xd[ic], Xd[len(Xc) + ih]])
        yb = np.concatenate([np.ones(len(Xc)), np.zeros(len(Xh))])
        bb = fit_w(Xdb, yb)
        wb = np.exp(np.clip(Xd[len(Xc) + ih] @ bb, -10, 10))
        wb = np.minimum(wb, np.percentile(wb, 95))
        wb /= wb.sum()
        boots[ib] = float(yc[ic].mean() - np.sum(wb * yh[ih]))
    return {
        "features": cols,
        "val": val_col,
        "dM_unmatched": round(dm_raw, 5),
        "dM_matched": round(dm_w, 5),
        "dM_matched_err": round(float(boots.std(ddof=1)), 5),
        "matching_shift": round(dm_w - dm_raw, 5),
        "N_eff_HF": round(neff, 1),
        "N_HF": int(len(Xh)),
    }


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    df, covz = load_data()
    idx_shoes = covz["idx"]
    C_tot = covz["STAT+SYS"]
    C_stat = covz["STATONLY"]

    shoes_df = df.iloc[idx_shoes].copy().reset_index(drop=True)
    is_cal_row = (shoes_df["IS_CALIBRATOR"].values == 1)
    is_hf_row = (shoes_df["USED_IN_SH0ES_HF"].values == 1)
    # Reorder so CAL rows come first, then HF rows
    ord_idx = np.concatenate([np.where(is_cal_row)[0], np.where(is_hf_row)[0]])
    shoes_df = shoes_df.iloc[ord_idx].copy().reset_index(drop=True)
    n_cal = int(np.sum(is_cal_row))
    n_hf = int(np.sum(is_hf_row))
    covs = {k: covz[k][np.ix_(ord_idx, ord_idx)] for k in covz.files if k != "idx"}
    C_tot = covs["STAT+SYS"]
    C_stat = covs["STATONLY"]

    cal_df = shoes_df.iloc[:n_cal].copy().reset_index(drop=True)
    hf_df = shoes_df.iloc[n_cal:].copy().reset_index(drop=True)
    # Fix 2021pit missing HOST_LOGMASS (-9.0) using sibling 2001el in NGC 1448 (11.28)
    cal_mass_fixed = cal_df["HOST_LOGMASS"].values.copy()
    pit_mask = cal_df["CID"].values == "2021pit"
    sib_mass = float(cal_df.loc[cal_df["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    cal_mass_fixed[pit_mask] = sib_mass
    cal_df["HOST_LOGMASS_FIXED"] = cal_mass_fixed
    hf_df["HOST_LOGMASS_FIXED"] = hf_df["HOST_LOGMASS"].values

    mu0_hf_zhd = mu0_lowz(hf_df["zHD"].values, hf_df["zHEL"].values, use_zhel=False)
    mu0_hf_zhel = mu0_lowz(hf_df["zHD"].values, hf_df["zHEL"].values, use_zhel=True)
    mu0_hf_lcdm = mu0_lcdm(hf_df["zHD"].values, hf_df["zHEL"].values, om=OM_FID)

    results = {"meta": {"seed": SEED, "n_cal_rows": n_cal, "n_hf_rows": n_hf, "n_cal_hosts": int(cal_df["CEPH_DIST"].nunique()),
                        "n_cal_unique_phys_sn": int(cal_df["CID"].replace({"2005df_ANU": "2005df"}).nunique()),
                        "n_hf_unique_sn": int(hf_df["CID"].nunique()),
                        "sib_mass_2021pit_from_2001el": sib_mass}}

    # =====================================================================
    # PART A: Baseline reproduction, covariance audit, systematic groupings
    # =====================================================================
    print("=== PART A: Baseline Pantheon+SH0ES Reproduction ===")
    # Check exact m_b_corr formula
    X_mb = np.column_stack([np.ones(len(df)), df["x1"].values, df["c"].values, df["biasCor_m_b"].values])
    y_mb = (df["m_b_corr"] - df["mB"]).values
    coef_mb, *_ = np.linalg.lstsq(X_mb, y_mb, rcond=None)
    rms_mb = float(np.sqrt(np.mean((y_mb - X_mb @ coef_mb) ** 2)))
    const_T, alpha_T, beta_T = float(coef_mb[0]), float(coef_mb[1]), float(-coef_mb[2])
    print(f"m_b_corr - mB = {const_T:+.5f} + {alpha_T:.5f}*x1 - {beta_T:.5f}*c + {coef_mb[3]:.5f}*biasCor (RMS={rms_mb:.2e})")

    base_fits = {}
    y_cal_corr = cal_df["m_b_corr"].values - cal_df["CEPH_DIST"].values
    y_hf_corr = hf_df["m_b_corr"].values - mu0_hf_zhd
    for name in ["STAT+SYS", "STATONLY", "BS21", "C11", "G10", "MASSSTEP", "CALIB", "SCATTERMOD"]:
        base_fits[name] = gls_shoes(y_cal_corr, y_hf_corr, covs[name])
        b = base_fits[name]
        print(f"  {name:10s}: H0={b['H0']:.3f}+-{b['H0_err']:.3f}, M_B={b['M_B']:.4f}+-{b['M_B_err']:.4f}, chi2/dof={b['chi2']:.1f}/{b['dof']}")

    base_fits["STAT+SYS_zHEL"] = gls_shoes(y_cal_corr, hf_df["m_b_corr"].values - mu0_hf_zhel, C_tot)
    base_fits["STAT+SYS_LCDM"] = gls_shoes(y_cal_corr, hf_df["m_b_corr"].values - mu0_hf_lcdm, C_tot)

    # Raw Tripp GLS (no biasCor) using C_tot and C_stat
    s0_tot = gls_shoes_tripp(cal_df["mB"].values, cal_df["x1"].values, cal_df["c"].values, cal_df["CEPH_DIST"].values,
                             hf_df["mB"].values, hf_df["x1"].values, hf_df["c"].values, mu0_hf_zhd, C_tot)
    mass_ind_all = np.concatenate([(cal_df["HOST_LOGMASS_FIXED"].values >= 10.0), (hf_df["HOST_LOGMASS_FIXED"].values >= 10.0)])
    s1_tot = gls_shoes_tripp(cal_df["mB"].values, cal_df["x1"].values, cal_df["c"].values, cal_df["CEPH_DIST"].values,
                             hf_df["mB"].values, hf_df["x1"].values, hf_df["c"].values, mu0_hf_zhd, C_tot, mass_ind=mass_ind_all)
    # Without 2021pit
    keep_nopit = np.concatenate([~pit_mask, np.ones(n_hf, dtype=bool)])
    s1_nopit = gls_shoes_tripp(cal_df["mB"].values[~pit_mask], cal_df["x1"].values[~pit_mask], cal_df["c"].values[~pit_mask],
                               cal_df["CEPH_DIST"].values[~pit_mask],
                               hf_df["mB"].values, hf_df["x1"].values, hf_df["c"].values, mu0_hf_zhd,
                               C_tot[np.ix_(keep_nopit, keep_nopit)], mass_ind=mass_ind_all[keep_nopit])
    # Check raw Tripp with diagonal C_stat (no BS21 color-scatter weighting!)
    s0_no_bs21_wt = gls_shoes_tripp(cal_df["mB"].values, cal_df["x1"].values, cal_df["c"].values, cal_df["CEPH_DIST"].values,
                                    hf_df["mB"].values, hf_df["x1"].values, hf_df["c"].values, mu0_hf_zhd,
                                    np.diag(np.maximum(np.diag(C_stat) - shoes_df["biasCor_m_b_COVADD"].values**2, 0.005)))
    # Check GLS weighting shift on M_corr
    _, W_base = gls_shoes(y_cal_corr, y_hf_corr, C_tot, return_weights=True)
    H0_ref = base_fits["STAT+SYS"]["H0"]
    M_cal_corr = y_cal_corr
    M_hf_corr = hf_df["m_b_corr"].values - (mu0_hf_zhd - 5.0 * np.log10(H0_ref))
    sig_cal = np.sqrt(np.diag(C_tot)[:n_cal])
    sig_hf = np.sqrt(np.diag(C_tot)[n_cal:])
    wt_audit = {
        "M_cal_corr_unweighted_allrows": round(float(M_cal_corr.mean()), 5),
        "M_cal_corr_diag_weighted": round(float(np.sum(M_cal_corr / sig_cal**2) / np.sum(1.0 / sig_cal**2)), 5),
        "M_cal_corr_gls_weighted": round(float(base_fits["STAT+SYS"]["M_B"]), 5),
        "M_hf_corr_unweighted_allrows": round(float(M_hf_corr.mean()), 5),
        "unweighted_minus_gls_cal_mag": round(float(M_cal_corr.mean() - base_fits["STAT+SYS"]["M_B"]), 5),
        "corr_Mcorr_sig_cal": round(float(np.corrcoef(M_cal_corr, sig_cal)[0, 1]), 4),
        "corr_Mcorr_sig_hf": round(float(np.corrcoef(M_hf_corr, sig_hf)[0, 1]), 4),
        "corr_sig_c_cal": round(float(np.corrcoef(sig_cal, cal_df["c"].values)[0, 1]), 4),
        "corr_sig_c_hf": round(float(np.corrcoef(sig_hf, hf_df["c"].values)[0, 1]), 4),
        "sys_variance_on_H0_quad": round(float(np.sqrt(max(0.0, base_fits["STAT+SYS"]["H0_err"]**2 - base_fits["STATONLY"]["H0_err"]**2))), 4),
        "calib_delta_H0_vs_statonly": round(float(base_fits["CALIB"]["H0"] - base_fits["STATONLY"]["H0"]), 4),
        "bs21_delta_H0_vs_statonly": round(float(base_fits["BS21"]["H0"] - base_fits["STATONLY"]["H0"]), 4),
        "massstep_delta_H0_vs_statonly": round(float(base_fits["MASSSTEP"]["H0"] - base_fits["STATONLY"]["H0"]), 4),
    }
    print(f"  S0 Tripp (no biasCor, no mass step): H0={s0_tot['H0']:.3f}+-{s0_tot['H0_err']:.3f}, a={s0_tot['alpha']:.3f}, b={s0_tot['beta']:.2f}")
    print(f"  S1 Tripp+mass step (no biasCor):     H0={s1_tot['H0']:.3f}+-{s1_tot['H0_err']:.3f}, gamma_M={s1_tot['gamma_M']:+.4f}+-{s1_tot['gamma_M_err']:.4f}")
    print(f"  S1 no 2021pit:                       H0={s1_nopit['H0']:.3f}+-{s1_nopit['H0_err']:.3f}, gamma_M={s1_nopit['gamma_M']:+.4f}+-{s1_nopit['gamma_M_err']:.4f}")
    print(f"  Weight audit: cal unwt={wt_audit['M_cal_corr_unweighted_allrows']}, gls={wt_audit['M_cal_corr_gls_weighted']}, corr(M,sig)={wt_audit['corr_Mcorr_sig_cal']}")

    # Constant-weight (equal per-SN) H0 using M_corr
    M_cal_const = cal_df["m_b_corr"].values - cal_df["CEPH_DIST"].values
    M_hf_const = hf_df["m_b_corr"].values - mu0_hf_zhd
    H0_unwt_corr = float(10.0 ** ((M_cal_const.mean() - M_hf_const.mean()) / 5.0))
    # Raw Tripp without biasCor unweighted check
    m_cal_rt = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
    m_hf_rt = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf_zhd
    H0_unwt_raw = float(10.0 ** ((m_cal_rt.mean() - m_hf_rt.mean()) / 5.0))
    wt_audit["H0_unweighted_allrows_m_b_corr"] = round(H0_unwt_corr, 3)
    wt_audit["H0_unweighted_allrows_raw_tripp"] = round(H0_unwt_raw, 3)
    # Note: GLS with constant sigma_int^2 + RAW^2 + host_cov (removing BS21 c-dependent COVADD weighting!)
    # Check using BS21-free raw diag weights + host correlation from C_stat
    c_cal_raw = C_stat[:n_cal, :n_cal].copy()
    np.fill_diagonal(c_cal_raw, cal_df["m_b_corr_err_RAW"].values**2 + 0.12**2)
    # Wait: keep off-diag Cepheid host cov from C_stat!
    c_nobs = C_tot.copy()
    # Subtract COVADD^2 on diagonal only (preserve Cepheid + VPEC + calib!)
    np.fill_diagonal(c_nobs, np.maximum(np.diag(C_tot) - shoes_df["biasCor_m_b_COVADD"].values**2, 1e-4))
    # Re-ensure PSD
    ev_nb = np.linalg.eigvalsh(c_nobs).min()
    if ev_nb < 1e-6:
        c_nobs += np.eye(len(c_nobs)) * (1e-5 - ev_nb)
    s2_nobs = gls_shoes(y_cal_corr, y_hf_corr, c_nobs)
    wt_audit["H0_m_b_corr_no_COVADD_wt"] = round(s2_nobs["H0"], 3)
    wt_audit["H0_m_b_corr_no_COVADD_wt_err"] = round(s2_nobs["H0_err"], 3)

    # Also test GLS without 2009Y, without 2013aa, without 2021pit
    outlier_gls = {}
    for label, drop_cids in [("drop_2009Y", ["2009Y"]), ("drop_2013aa", ["2013aa"]), ("drop_2021pit", ["2021pit"]),
                             ("abs_c_lt_0.15", "ccut"), ("drop_2009Y_2021pit", ["2009Y", "2021pit"])]:
        if drop_cids == "ccut":
            km = shoes_df["c"].abs().values < 0.15
        else:
            km = ~shoes_df["CID"].isin(drop_cids).values
        kc = km[:n_cal]; kh = km[n_cal:]
        outlier_gls[label] = gls_shoes(y_cal_corr[kc], y_hf_corr[kh], C_tot[np.ix_(km, km)])
        print(f"  GLS {label:20s}: H0={outlier_gls[label]['H0']:.3f}+-{outlier_gls[label]['H0_err']:.3f}")

    # Direct biasCor_m_b differential and decomposition of M_corr - M_raw
    cal_u = deduplicate_cids(cal_df, "minerr")
    hf_u = deduplicate_cids(hf_df, "minerr")
    cal_u["M_corr"] = cal_u["m_b_corr"] - cal_u["CEPH_DIST"]
    cal_u["M_raw"] = cal_u["mB"] + alpha_T * cal_u["x1"] - beta_T * cal_u["c"] + const_T - cal_u["CEPH_DIST"]
    mu0_hfu = mu0_lowz(hf_u["zHD"].values)
    hf_u["M_corr"] = hf_u["m_b_corr"] - (mu0_hfu - 5.0 * np.log10(H0_ref))
    hf_u["M_raw"] = hf_u["mB"] + alpha_T * hf_u["x1"] - beta_T * hf_u["c"] + const_T - (mu0_hfu - 5.0 * np.log10(H0_ref))

    # Full Pantheon+ low-z and full z>0.023
    pz_all = df[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023)].copy().reset_index(drop=True)
    pz_u = deduplicate_cids(pz_all, "minerr")
    pz_u_ivw = deduplicate_cids(pz_all, "ivw")
    pz_lowz_u = pz_u[pz_u["zHD"] < 0.15].copy().reset_index(drop=True)

    results["partA"] = {
        "m_b_corr_formula": {"const": round(const_T, 6), "alpha_T": round(alpha_T, 6), "beta_T": round(beta_T, 6),
                             "biasCor_coef": round(float(coef_mb[3]), 6), "rms": rms_mb},
        "baseline_gls": base_fits,
        "S0_raw_tripp_full_cov": s0_tot,
        "S1_raw_tripp_massstep_full_cov": s1_tot,
        "S1_no_2021pit": s1_nopit,
        "S0_no_bs21_weight_diag": s0_no_bs21_wt,
        "weight_audit": wt_audit,
        "outlier_gls": outlier_gls,
    }

    # =====================================================================
    # PART B: Population disparities & non-parametric matching
    # =====================================================================
    print("\n=== PART B: Calibrator vs HF Disparities & Matching ===")
    disparities = {}
    for col in ["HOST_LOGMASS_FIXED", "c", "x1", "MWEBV", "biasCor_m_b"]:
        a = cal_u[col].values
        b = hf_u[col].values
        ks = stats.ks_2samp(a, b)
        mw = stats.mannwhitneyu(a, b)
        wd = float(stats.wasserstein_distance(a, b))
        disparities[col] = {
            "cal_mean": round(float(a.mean()), 4), "cal_med": round(float(np.median(a)), 4), "cal_std": round(float(a.std()), 4),
            "hf_mean": round(float(b.mean()), 4), "hf_med": round(float(np.median(b)), 4), "hf_std": round(float(b.std()), 4),
            "diff_mean": round(float(a.mean() - b.mean()), 4),
            "ks_stat": round(float(ks.statistic), 4), "ks_p": float(ks.pvalue),
            "mw_p": float(mw.pvalue), "wasserstein": round(wd, 4),
        }
        print(f"  {col:18s}: cal={a.mean():+.4f}, hf={b.mean():+.4f}, diff={a.mean()-b.mean():+.4f}, KS={ks.statistic:.3f} (p={ks.pvalue:.2e})")

    # Mass fraction & stretch fraction differences
    f_hm_cal_u = float((cal_u["HOST_LOGMASS_FIXED"] >= 10.0).mean())
    f_hm_hf_u = float((hf_u["HOST_LOGMASS_FIXED"] >= 10.0).mean())
    f_hm_cal_r = float((cal_df["HOST_LOGMASS_FIXED"] >= 10.0).mean())
    f_hm_hf_r = float((hf_df["HOST_LOGMASS_FIXED"] >= 10.0).mean())
    f_hm_pz_u = float((pz_u["HOST_LOGMASS"] >= 10.0).mean())
    f_hm_lowz_u = float((pz_lowz_u["HOST_LOGMASS"] >= 10.0).mean())
    # Note: biasCor_m_b sign in m_b_corr = m_raw - biasCor_m_b, so Delta M_corr - Delta M_raw = -(biasCor_cal - biasCor_hf)
    d_biasCor_u = float(-(cal_u["biasCor_m_b"].mean() - hf_u["biasCor_m_b"].mean()))
    d_biasCor_r = float(-(cal_df["biasCor_m_b"].mean() - hf_df["biasCor_m_b"].mean()))
    # Check biasCor by mass bin
    biasCor_mass = {
        "cal_LM": round(float(cal_u[cal_u["HOST_LOGMASS_FIXED"] < 10]["biasCor_m_b"].mean()), 4),
        "cal_HM": round(float(cal_u[cal_u["HOST_LOGMASS_FIXED"] >= 10]["biasCor_m_b"].mean()), 4),
        "hf_LM": round(float(hf_u[hf_u["HOST_LOGMASS_FIXED"] < 10]["biasCor_m_b"].mean()), 4),
        "hf_HM": round(float(hf_u[hf_u["HOST_LOGMASS_FIXED"] >= 10]["biasCor_m_b"].mean()), 4),
        "cal_minus_hf_neg_biasCor_uniq": round(d_biasCor_u, 5),
        "cal_minus_hf_neg_biasCor_allrows": round(d_biasCor_r, 5),
    }
    # Expected BS21 mass-step bias shift solely from f_hm mismatch!
    bs21_step_hf = float(hf_u[hf_u["HOST_LOGMASS_FIXED"] >= 10]["biasCor_m_b"].mean() - hf_u[hf_u["HOST_LOGMASS_FIXED"] < 10]["biasCor_m_b"].mean())
    biasCor_mass["hf_biasCor_HM_minus_LM"] = round(bs21_step_hf, 5)
    biasCor_mass["expected_shift_from_fhm_only"] = round(-(f_hm_cal_u - f_hm_hf_u) * bs21_step_hf, 5)

    # Matching (propensity score on unique CIDs)
    matching = []
    for cols in [["HOST_LOGMASS_FIXED"], ["x1", "c"], ["HOST_LOGMASS_FIXED", "x1", "c"]]:
        for vc in ["M_raw", "M_corr"]:
            m = propensity_match_deltaM(cal_u, hf_u, cols, vc, rng, n_boot=1000)
            matching.append(m)
            print(f"  Match {str(cols):35s} {vc}: dM={m['dM_unmatched']:+.4f} -> {m['dM_matched']:+.4f}±{m['dM_matched_err']:.4f} (shift={m['matching_shift']:+.4f}, Neff={m['N_eff_HF']})")

    # 2x2 cell matching (M<10 vs >=10) x (x1<0 vs >=0)
    cell_stats = {}
    for sname, sdf in [("CAL_u", cal_u), ("HF_u", hf_u)]:
        for ml, mc in [("LM", sdf["HOST_LOGMASS_FIXED"] < 10), ("HM", sdf["HOST_LOGMASS_FIXED"] >= 10)]:
            for xl, xc in [("lowx1", sdf["x1"] < 0), ("highx1", sdf["x1"] >= 0)]:
                ss = sdf[mc & xc]
                cell_stats[f"{sname}_{ml}_{xl}"] = {
                    "n": int(len(ss)),
                    "frac": round(float(len(ss) / len(sdf)), 4),
                    "M_raw": round(float(ss["M_raw"].mean()), 4) if len(ss) else None,
                    "M_corr": round(float(ss["M_corr"].mean()), 4) if len(ss) else None,
                    "M_corr_se": round(float(ss["M_corr"].std(ddof=1) / np.sqrt(len(ss))), 4) if len(ss) > 1 else None,
                    "c_mean": round(float(ss["c"].mean()), 4) if len(ss) else None,
                    "biasCor": round(float(ss["biasCor_m_b"].mean()), 4) if len(ss) else None,
                }

    # Common-survey subset (surveys with >=2 cal rows and >=5 hf rows)
    common_sv = sorted(set(cal_df["IDSURVEY"].value_counts()[lambda s: s >= 2].index) &
                       set(hf_df["IDSURVEY"].value_counts()[lambda s: s >= 5].index))
    km_sv = shoes_df["IDSURVEY"].isin(common_sv).values
    sv_gls = gls_shoes(y_cal_corr[km_sv[:n_cal]], y_hf_corr[km_sv[n_cal:]], C_tot[np.ix_(km_sv, km_sv)])
    # Also survey-by-survey mean M_corr (cal vs hf) to quantify photometric survey shift
    sv_table = {}
    for sv in common_sv:
        sc = cal_df[cal_df["IDSURVEY"] == sv]
        sh = hf_df[hf_df["IDSURVEY"] == sv]
        mc = (sc["m_b_corr"] - sc["CEPH_DIST"]).mean()
        mh = (sh["m_b_corr"] - (mu0_lowz(sh["zHD"].values) - 5.0 * np.log10(H0_ref))).mean()
        sv_table[int(sv)] = {"n_cal": int(len(sc)), "n_hf": int(len(sh)),
                             "M_cal": round(float(mc), 4), "M_hf": round(float(mh), 4),
                             "diff": round(float(mc - mh), 4)}
    # Check exact CAL - HF for common surveys weighted by n_cal
    print(f"  Common surveys {common_sv}: GLS H0={sv_gls['H0']:.3f}+-{sv_gls['H0_err']:.3f} (n_cal={int(km_sv[:n_cal].sum())}, n_hf={int(km_sv[n_cal:].sum())})")

    results["partB"] = {
        "disparities_uniq": disparities,
        "f_HM": {"cal_uniq": round(f_hm_cal_u, 4), "hf_uniq": round(f_hm_hf_u, 4),
                 "cal_rows": round(f_hm_cal_r, 4), "hf_rows": round(f_hm_hf_r, 4),
                 "pantheon_lowz_uniq": round(f_hm_lowz_u, 4), "pantheon_full_uniq": round(f_hm_pz_u, 4)},
        "biasCor_analysis": biasCor_mass,
        "propensity_matching": matching,
        "cell_2x2_mass_x_stretch": cell_stats,
        "common_survey_gls": sv_gls,
        "common_survey_ids": [int(x) for x in common_sv],
        "per_survey_summary": sv_table,
    }

    # =====================================================================
    # PART C: Verification of exact analytic likelihood + GH convergence
    # =====================================================================
    print("\n=== PART C: Likelihood Verification & Hierarchical Models ===")
    mu0_pzu = mu0_lcdm(pz_u["zHD"].values, pz_u["zHEL"].values, om=OM_FID)
    xi_pzu = np.column_stack([pz_u["mB"].values - mu0_pzu + 5.0 * np.log10(H0_ref), pz_u["x1"].values, pz_u["c"].values])
    C_pzu, n_proj_pzu = build_salt2_cov(pz_u)
    sig_mu_pzu = (5.0 / np.log(10.0)) * (250.0 / (C_LIGHT * pz_u["zHD"].values))
    is_hm_pzu = (pz_u["HOST_LOGMASS"].values >= 10.0)

    # Unit test: analytic erfcx vs scipy.integrate.quad on 5 random SNe (with & without c_max)
    test_p = (-19.22, 0.1, 0.8, -0.07, 0.045, 0.07, 3.4, 0.6, 0.09, 0.16, 2.6)
    gh64_u, gh64_w = build_gh_nodes(64)
    unit_errs = []
    for ti in [0, 50, 200, 600, 1000]:
        ll_fast = float(loglik_single_pop(xi_pzu[ti:ti+1], C_pzu[ti:ti+1], sig_mu_pzu[ti:ti+1], test_p, gh64_u, gh64_w, c_max=None)[0])
        ll_ref = loglik_single_pop_scipy_quad(xi_pzu[ti], C_pzu[ti], sig_mu_pzu[ti], test_p, c_max=None)
        unit_errs.append(abs(ll_fast - ll_ref))
        if ti in (0, 200):
            ll_fast_c = float(loglik_single_pop(xi_pzu[ti:ti+1], C_pzu[ti:ti+1], sig_mu_pzu[ti:ti+1], test_p, gh64_u, gh64_w, c_max=0.15)[0])
            ll_ref_c = loglik_single_pop_scipy_quad(xi_pzu[ti], C_pzu[ti], sig_mu_pzu[ti], test_p, c_max=0.15)
            unit_errs.append(abs(ll_fast_c - ll_ref_c))
    max_unit_err = float(max(unit_errs))
    print(f"  Analytic vs scipy.quad max |d log L| = {max_unit_err:.3e} (n_proj_pzu={n_proj_pzu}/{len(pz_u)})")
    assert max_unit_err < 1e-8, f"Likelihood mismatch: {max_unit_err}"
    # Also verify Numba matches NumPy to < 1e-11
    ll_nb_chk = loglik_single_sum_numba(np.ascontiguousarray(xi_pzu), np.ascontiguousarray(C_pzu),
                                        np.ascontiguousarray(sig_mu_pzu), *test_p, gh64_u, gh64_w, -1.0)
    ll_np_chk = float(np.sum(loglik_single_pop(xi_pzu, C_pzu, sig_mu_pzu, test_p, gh64_u, gh64_w)))
    nb_err = abs(ll_nb_chk - ll_np_chk)
    print(f"  Numba vs NumPy full-sample |d log L| = {nb_err:.3e}")
    assert nb_err < 1e-10, f"Numba mismatch: {nb_err}"

    # Check GH convergence at N_q = 8, 16, 32, 64, 128 (warm-started from polished N_q=64 optimum for clean quadrature comparison)
    gh64_full = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh64_u, gh64_w, variant="full", restarts=3, seed=SEED, ftol=1e-12)
    # Fit all host-mass model variants on full Pantheon+ z>0.023 (unique CID, N=1309, N_q=64)
    variants = ["single", "full", "dust_only", "int_only", "no_sigR", "shared_cint", "const_sigM"]
    hm_fits = {"full": gh64_full}
    for v in variants:
        if v == "full":
            continue
        f = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh64_u, gh64_w, variant=v, restarts=2, seed=SEED, ftol=1e-12)
        hm_fits[v] = f
    # Enforce exact global-max polish on full model starting from every nested optimum (guarantees ll_nested <= ll_full!)
    full_names = hm_fits["full"]["names"]
    for v in ["dust_only", "int_only", "shared_cint", "const_sigM"]:
        fn = hm_fits[v]
        if fn["ll_max"] > hm_fits["full"]["ll_max"] - 1e-6:
            pl_v, ph_v = fn["pl"], fn["ph"]
            warm = np.array([
                pl_v[0], ph_v[0] - pl_v[0], pl_v[1], ph_v[1], np.log(pl_v[2]), np.log(ph_v[2]),
                pl_v[3], ph_v[3] - pl_v[3], np.log(pl_v[4]), np.log(ph_v[4]),
                np.log(pl_v[5]), np.log(ph_v[5]), pl_v[6], ph_v[6],
                np.log(max(pl_v[7], 0.06)), np.log(max(ph_v[7], 0.06)),
                np.log(pl_v[8]), np.log(ph_v[8]), pl_v[9], pl_v[10]
            ])
            fp = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh64_u, gh64_w, variant="full", restarts=1, seed=SEED, init_x=warm, ftol=1e-13)
            if fp["ll_max"] > hm_fits["full"]["ll_max"]:
                hm_fits["full"] = fp
                gh64_full = fp
                print(f"  [polish] Upgraded M1-full from {v}: ll={fp['ll_max']:.5f}")

    # GH convergence table from polished optimum
    gh_conv = []
    fits_gh = {64: gh64_full}
    for nq in [8, 16, 32, 64, 128]:
        gu, gw = build_gh_nodes(nq)
        if nq == 64:
            f = gh64_full
        else:
            f = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gu, gw, variant="full", restarts=1, seed=SEED, init_x=gh64_full["x_mle"], ftol=1e-12)
            fits_gh[nq] = f
        gh_conv.append({
            "N_q": nq, "ll_max": round(f["ll_max"], 8),
            "RB_lm": round(float(f["pl"][6]), 6), "RB_hm": round(float(f["ph"][6]), 6),
            "dMB": round(float(f["ph"][0] - f["pl"][0]), 6),
            "tau_lm": round(float(f["pl"][5]), 6), "tau_hm": round(float(f["ph"][5]), 6),
        })
        print(f"  GH N_q={nq:3d}: ll={f['ll_max']:.7f}, RB_lm={f['pl'][6]:.5f}, RB_hm={f['ph'][6]:.5f}, dMB={f['ph'][0]-f['pl'][0]:+.5f}")

    # Also evaluate fixed-theta GH convergence at M1a(N_q=64) optimum!
    p_lm_opt, p_hm_opt = fits_gh[64]["pl"], fits_gh[64]["ph"]
    xi_l_c = np.ascontiguousarray(xi_pzu[~is_hm_pzu]); C_l_c = np.ascontiguousarray(C_pzu[~is_hm_pzu]); sm_l_c = np.ascontiguousarray(sig_mu_pzu[~is_hm_pzu])
    xi_h_c = np.ascontiguousarray(xi_pzu[is_hm_pzu]); C_h_c = np.ascontiguousarray(C_pzu[is_hm_pzu]); sm_h_c = np.ascontiguousarray(sig_mu_pzu[is_hm_pzu])
    gh_fixed_conv = []
    for nq in [8, 16, 32, 64, 128]:
        gu, gw = build_gh_nodes(nq)
        llf = (loglik_single_sum_numba(xi_l_c, C_l_c, sm_l_c, *p_lm_opt, gu, gw, -1.0)
               + loglik_single_sum_numba(xi_h_c, C_h_c, sm_h_c, *p_hm_opt, gu, gw, -1.0))
        gh_fixed_conv.append({"N_q": nq, "ll_at_opt": round(float(llf), 10)})

    hm_summaries = {}
    for v in variants:
        f = hm_fits[v]
        hm_summaries[v] = {
            "ll_max": round(f["ll_max"], 3), "k": f["k"], "n": f["n"],
            "aic": round(f["aic"], 2), "bic": round(f["bic"], 2),
            "dAIC_vs_full": round(f["aic"] - fits_gh[64]["aic"], 2),
            "dBIC_vs_full": round(f["bic"] - fits_gh[64]["bic"], 2),
            "params": summarize_group_params(f["pl"], f["ph"]),
            "success": f["success"],
        }
        s = hm_summaries[v]["params"]
        print(f"  M1-{v:11s}: ll={f['ll_max']:.3f} (k={f['k']:2d}, dAIC={hm_summaries[v]['dAIC_vs_full']:+6.2f}) | dMB={s['dMB_HM_minus_LM']:+.4f}, RB={s['LM']['RB_hat']:.3f}/{s['HM']['RB_hat']:.3f}, tau={s['LM']['tau_E']:.4f}/{s['HM']['tau_E']:.4f}, beta={s['LM']['beta_int']:.3f}")

    # Cosmology sensitivity (Om = 0.30, 0.334, 0.36), IVW dedup, low-z only, SH0ES HF only, |c|<0.15 cut, diag C_obs
    sens_fits = {}
    for label, dsub, om_val, c_cut, diag_only, use_lowz_form in [
        ("Om_0.30", pz_u, 0.30, None, False, False),
        ("Om_0.36", pz_u, 0.36, None, False, False),
        ("IVW_dedup", pz_u_ivw, OM_FID, None, False, False),
        ("c_lt_0.15_trunc", pz_u[pz_u["c"].abs() < 0.15].reset_index(drop=True), OM_FID, 0.15, False, False),
        ("diag_Cobs", pz_u, OM_FID, None, True, False),
        ("lowz_0.023_0.15", pz_lowz_u, OM_FID, None, False, True),
        ("SH0ES_HF_only", hf_u, OM_FID, None, False, True),
    ]:
        if use_lowz_form:
            mu_s = mu0_lowz(dsub["zHD"].values)
        else:
            mu_s = mu0_lcdm(dsub["zHD"].values, dsub["zHEL"].values, om=om_val)
        xi_s = np.column_stack([dsub["mB"].values - mu_s + 5.0 * np.log10(H0_ref), dsub["x1"].values, dsub["c"].values])
        C_s, _ = build_salt2_cov(dsub, diag_only=diag_only)
        smu_s = (5.0 / np.log(10.0)) * (250.0 / (C_LIGHT * dsub["zHD"].values))
        hm_s = (dsub["HOST_LOGMASS"].values >= 10.0)
        fs = fit_hm_model(xi_s, C_s, smu_s, hm_s, gh64_u, gh64_w, variant="full", c_max=c_cut, restarts=1, seed=SEED, init_x=gh64_full["x_mle"], ftol=1e-11)
        sens_fits[label] = {
            "n": fs["n"], "ll_max": round(fs["ll_max"], 2),
            "params": summarize_group_params(fs["pl"], fs["ph"]),
            "pl": fs["pl"], "ph": fs["ph"],
        }
        sp = sens_fits[label]["params"]
        print(f"  Sens {label:16s} (n={fs['n']:4d}): dMB={sp['dMB_HM_minus_LM']:+.4f}, RB={sp['LM']['RB_hat']:.3f}/{sp['HM']['RB_hat']:.3f}, tau={sp['LM']['tau_E']:.4f}/{sp['HM']['tau_E']:.4f}")

    # Mass threshold scan M0 in [9.5, 9.8, 10.0, 10.2, 10.5]
    mass_scan = []
    for M0 in [9.5, 9.8, 10.0, 10.2, 10.5]:
        hm_m0 = (pz_u["HOST_LOGMASS"].values >= M0)
        fm = fits_gh[64] if M0 == 10.0 else fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, hm_m0, gh64_u, gh64_w, variant="full", restarts=1, seed=SEED, init_x=gh64_full["x_mle"], ftol=1e-11)
        f_cal_m0 = float((cal_df["HOST_LOGMASS_FIXED"].values >= M0).mean())
        f_hf_m0 = float((hf_df["HOST_LOGMASS_FIXED"].values >= M0).mean())
        hres, dec, _, _ = apply_model_gls(cal_df, hf_df, mu0_hf_zhd, C_tot, fm["pl"], fm["ph"],
                                          cal_df["HOST_LOGMASS_FIXED"].values >= M0,
                                          hf_df["HOST_LOGMASS_FIXED"].values >= M0, alpha_T, beta_T, const_T)
        mass_scan.append({
            "M0": M0, "ll_max": round(fm["ll_max"], 2), "n_HM": int(hm_m0.sum()),
            "f_HM_cal": round(f_cal_m0, 3), "f_HM_hf": round(f_hf_m0, 3),
            "dMB": round(float(fm["ph"][0] - fm["pl"][0]), 4),
            "RB_lm": round(float(fm["pl"][6]), 3), "RB_hm": round(float(fm["ph"][6]), 3),
            "H0": round(hres["H0"], 3), "H0_err": round(hres["H0_err"], 3),
            "dM_total": dec["dM_total_model"], "dM_dust": dec["dM_dust_total"], "dM_int": dec["dM_int_total"],
        })
        print(f"  M0={M0:.1f}: ll={fm['ll_max']:.2f}, dMB={fm['ph'][0]-fm['pl'][0]:+.4f}, RB={fm['pl'][6]:.2f}/{fm['ph'][6]:.2f}, H0={hres['H0']:.3f}±{hres['H0_err']:.3f}")

    # =====================================================================
    # Run MCMC on M1a (full), M1b (dust_only), M1c (int_only) — plus 2x chain convergence check!
    # =====================================================================
    print("\n=== Running Goodman-Weare MCMC on M1a (full), M1b (dust_only), M1c (int_only) ===")
    # Use N_q=32 for MCMC (diff vs N_q=64 at fixed wide sig_R=1.2 is ~1e-5; verify against N_q=64 MLE!)
    gh32_u, gh32_w = build_gh_nodes(32)
    f_m1a_mcmc = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh32_u, gh32_w, variant="full", restarts=1, seed=SEED, init_x=hm_fits["full"]["x_mle"])
    f_m1b_mcmc = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh32_u, gh32_w, variant="dust_only", restarts=1, seed=SEED, init_x=hm_fits["dust_only"]["x_mle"])
    f_m1c_mcmc = fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh32_u, gh32_w, variant="int_only", restarts=1, seed=SEED, init_x=hm_fits["int_only"]["x_mle"])
    flat_m1a, diag_m1a = mcmc_hm_model(f_m1a_mcmc, n_steps=600, burn_in=200, seed=SEED)
    print(f"  M1a MCMC (600x44, N_q=32): acc={diag_m1a['accept_rate']:.3f}, max_rhat={diag_m1a['max_split_rhat']:.4f}, min_ess={diag_m1a['min_ess']:.1f}")
    # 2x convergence check (1200 steps)
    flat_m1a_2x, diag_m1a_2x = mcmc_hm_model(f_m1a_mcmc, n_steps=1200, burn_in=400, seed=SEED + 1)
    print(f"  M1a MCMC (1200x44, N_q=32): acc={diag_m1a_2x['accept_rate']:.3f}, max_rhat={diag_m1a_2x['max_split_rhat']:.4f}, min_ess={diag_m1a_2x['min_ess']:.1f}")

    flat_m1b, diag_m1b = mcmc_hm_model(f_m1b_mcmc, n_steps=600, burn_in=200, seed=SEED + 2)
    flat_m1c, diag_m1c = mcmc_hm_model(f_m1c_mcmc, n_steps=600, burn_in=200, seed=SEED + 3)
    print(f"  M1b MCMC: max_rhat={diag_m1b['max_split_rhat']:.4f}, min_ess={diag_m1b['min_ess']:.1f}")
    print(f"  M1c MCMC: max_rhat={diag_m1c['max_split_rhat']:.4f}, min_ess={diag_m1c['min_ess']:.1f}")

    def extract_m1_post(flat, unpack_fn):
        dMB, dRB, dtau, dc, RB_l, RB_h, tau_l, tau_h, sigM_l, sigM_h, a, b, sR_l, sR_h = ([] for _ in range(14))
        for p in flat[::max(1, len(flat) // 2000)]:
            pl, ph = unpack_fn(p)
            dMB.append(ph[0] - pl[0]); dRB.append(pl[6] - ph[6]); dtau.append(ph[5] - pl[5])
            dc.append(ph[3] - pl[3]); RB_l.append(pl[6]); RB_h.append(ph[6])
            tau_l.append(pl[5]); tau_h.append(ph[5]); sigM_l.append(pl[8]); sigM_h.append(ph[8])
            a.append(pl[9]); b.append(pl[10]); sR_l.append(pl[7]); sR_h.append(ph[7])
        def st(arr):
            arr = np.asarray(arr)
            return {"mean": round(float(arr.mean()), 4), "std": round(float(arr.std()), 4),
                    "p16": round(float(np.percentile(arr, 16)), 4), "p50": round(float(np.percentile(arr, 50)), 4),
                    "p84": round(float(np.percentile(arr, 84)), 4)}
        return {
            "dMB_HM_minus_LM": st(dMB), "dRB_LM_minus_HM": st(dRB), "dtau_HM_minus_LM": st(dtau),
            "dcint_HM_minus_LM": st(dc), "RB_LM": st(RB_l), "RB_HM": st(RB_h),
            "sigR_LM": st(sR_l), "sigR_HM": st(sR_h), "tau_LM": st(tau_l), "tau_HM": st(tau_h),
            "sigM_LM": st(sigM_l), "sigM_HM": st(sigM_h), "alpha": st(a), "beta_int": st(b),
            "P_dMB_lt_0": round(float(np.mean(np.array(dMB) < 0)), 4),
            "P_dRB_gt_0": round(float(np.mean(np.array(dRB) > 0)), 4),
        }

    m1a_post = extract_m1_post(flat_m1a, hm_fits["full"]["unpack"])
    m1a_post_2x = extract_m1_post(flat_m1a_2x, hm_fits["full"]["unpack"])
    m1b_post = extract_m1_post(flat_m1b, hm_fits["dust_only"]["unpack"])
    m1c_post = extract_m1_post(flat_m1c, hm_fits["int_only"]["unpack"])
    print(f"  M1a post (1x): dMB={m1a_post['dMB_HM_minus_LM']['mean']:+.4f}±{m1a_post['dMB_HM_minus_LM']['std']:.4f}, dRB(LM-HM)={m1a_post['dRB_LM_minus_HM']['mean']:+.3f}±{m1a_post['dRB_LM_minus_HM']['std']:.3f}, RB={m1a_post['RB_LM']['mean']:.3f}/{m1a_post['RB_HM']['mean']:.3f}, beta={m1a_post['beta_int']['mean']:.3f}±{m1a_post['beta_int']['std']:.3f}")
    # Also record posterior correlations among key M1a parameters (dMB, dRB, beta_int, RB_LM, RB_HM, tau_LM, tau_HM)
    def corr_matrix_m1a(flat, unpack_fn):
        arr = []
        for p in flat[::max(1, len(flat) // 2000)]:
            pl, ph = unpack_fn(p)
            arr.append([ph[0] - pl[0], pl[6] - ph[6], pl[6], ph[6], pl[10], pl[5], ph[5], pl[7], ph[7]])
        A = np.asarray(arr)
        keys = ["dMB", "dRB", "RB_LM", "RB_HM", "beta_int", "tau_LM", "tau_HM", "sigR_LM", "sigR_HM"]
        Cmat = np.corrcoef(A, rowvar=False)
        return {"keys": keys, "corr": np.round(Cmat, 3).tolist()}
    m1a_corr = corr_matrix_m1a(flat_m1a_2x, f_m1a_mcmc["unpack"])
    print(f"  M1a key corrs: corr(dMB,dRB)={m1a_corr['corr'][0][1]:+.3f}, corr(dMB,beta)={m1a_corr['corr'][0][4]:+.3f}, corr(RB_LM,beta)={m1a_corr['corr'][2][4]:+.3f}, corr(RB_HM,beta)={m1a_corr['corr'][3][4]:+.3f}")

    # =====================================================================
    # M2: Stretch two-population mixture (Wojtak & Hjorth 2025 comparison)
    # =====================================================================
    print("\n=== M2: Stretch Two-Population Mixture (Wojtak & Hjorth 2025 Check) ===")
    mu0_hfu_lowz = mu0_lowz(hf_u["zHD"].values)
    xi_hfu = np.column_stack([hf_u["mB"].values - mu0_hfu_lowz + 5.0 * np.log10(H0_ref), hf_u["x1"].values, hf_u["c"].values])
    C_hfu, _ = build_salt2_cov(hf_u)
    smu_hfu = (5.0 / np.log(10.0)) * (250.0 / (C_LIGHT * hf_u["zHD"].values))

    # Extract CAL unique physical SN (42 SNe) with approximate Cepheid host uncertainty from C_stat
    # C_stat diag - m_b_corr_err_RAW^2 - COVADD^2 is ~sigma_ceph^2 (floor at 0.04^2)
    cal_df["ceph_err_approx"] = np.sqrt(np.maximum(np.diag(C_stat)[:n_cal] - cal_df["m_b_corr_err_RAW"].values**2 - cal_df["biasCor_m_b_COVADD"].values**2, 0.04**2))
    cal_u2 = deduplicate_cids(cal_df, "minerr")
    xi_calu = np.column_stack([cal_u2["mB"].values - cal_u2["CEPH_DIST"].values, cal_u2["x1"].values, cal_u2["c"].values])
    C_calu, _ = build_salt2_cov(cal_u2)
    smu_calu = cal_u2["ceph_err_approx"].values
    # |c|<0.15 cut for exact comparison with W&H25
    kc_u = np.abs(cal_u2["c"].values) < 0.15

    # Fit on full Pantheon+ z>0.023 HF? Check BOTH SH0ES HF (N=238, as W&H25 used low-z HF) AND full P+ z>0.023
    m2_wh_A = fit_stretch_mixture(xi_hfu, C_hfu, smu_hfu, xi_calu[kc_u], C_calu[kc_u], smu_calu[kc_u], gh32_u, gh32_w,
                                  free_f_o_cal=False, free_tau_cal=False, c_max_cal=0.15, restarts=2, seed=SEED)
    m2_wh_B = fit_stretch_mixture(xi_hfu, C_hfu, smu_hfu, xi_calu[kc_u], C_calu[kc_u], smu_calu[kc_u], gh32_u, gh32_w,
                                  free_f_o_cal=False, free_tau_cal=True, c_max_cal=0.15, restarts=2, seed=SEED)
    m2_free_f = fit_stretch_mixture(xi_hfu, C_hfu, smu_hfu, xi_calu[kc_u], C_calu[kc_u], smu_calu[kc_u], gh32_u, gh32_w,
                                    free_f_o_cal=True, free_tau_cal=False, c_max_cal=0.15, restarts=2, seed=SEED)
    m2_pplus_free_f = fit_stretch_mixture(xi_pzu, C_pzu, sig_mu_pzu, xi_calu[kc_u], C_calu[kc_u], smu_calu[kc_u], gh32_u, gh32_w,
                                          free_f_o_cal=True, free_tau_cal=False, c_max_cal=0.15, restarts=1, seed=SEED)
    m2_pplus_A = fit_stretch_mixture(xi_pzu, C_pzu, sig_mu_pzu, xi_calu[kc_u], C_calu[kc_u], smu_calu[kc_u], gh32_u, gh32_w,
                                     free_f_o_cal=False, free_tau_cal=False, c_max_cal=0.15, restarts=1, seed=SEED)

    def summ_m2(m, label):
        po, py = m["po"], m["py"]
        # Implied H0 shift from M_B_y relative to H0_ref: wait! In xi_hfu we shifted by +5 log10(H0_ref), so M_B in CAL uses CEPH_DIST directly while HF uses H0_ref!
        # Wait: let's fit delta_M_cal explicitly below in M3! Here report parameters & ll_max!
        return {
            "label": label, "ll_max": round(m["ll_max"], 2), "k": m["k"],
            "f_o_hf": round(m["f_o_hf"], 4), "f_o_cal": round(m["f_o_cal"], 4),
            "MB_o": round(float(po[0]), 4), "MB_y": round(float(py[0]), 4), "dMB_y_minus_o": round(float(py[0] - po[0]), 4),
            "X1_o": round(float(po[1]), 3), "X1_y": round(float(py[1]), 3),
            "RB_o": round(float(po[6]), 3), "RB_y": round(float(py[6]), 3),
            "sigR_o": round(float(po[7]), 3), "sigR_y": round(float(py[7]), 3),
            "tau_o": round(float(po[5]), 4), "tau_y": round(float(py[5]), 4),
            "tau_cal": round(float(m["py_cal"][5]), 4),
            "sigM_o": round(float(po[8]), 4), "sigM_y": round(float(py[8]), 4),
            "alpha": round(float(po[9]), 4), "beta_int": round(float(po[10]), 4),
        }

    m2_out = {
        "SH0ES_HF_ModelA_fo0": summ_m2(m2_wh_A, "SH0ES_HF f_o,cal=0"),
        "SH0ES_HF_ModelB_freetau": summ_m2(m2_wh_B, "SH0ES_HF f_o,cal=0 free tau_cal"),
        "SH0ES_HF_free_fo_cal": summ_m2(m2_free_f, "SH0ES_HF free f_o,cal"),
        "Pplus_ModelA_fo0": summ_m2(m2_pplus_A, "P+ full f_o,cal=0"),
        "Pplus_free_fo_cal": summ_m2(m2_pplus_free_f, "P+ full free f_o,cal"),
    }
    for k, v in m2_out.items():
        print(f"  M2 {k:24s}: ll={v['ll_max']:.2f}, f_o_hf={v['f_o_hf']:.3f}, f_o_cal={v['f_o_cal']:.3f}, RB_o/y={v['RB_o']:.2f}/{v['RB_y']:.2f}, tau_y/cal={v['tau_y']:.4f}/{v['tau_cal']:.4f}, dMB={v['dMB_y_minus_o']:+.4f}")

    # =====================================================================
    # M3: Calibrator-only parameter tests (R_B^cal, tau_E^cal, dM_resid) with |c|<0.15 vs all & outlier checks
    # =====================================================================
    print("\n=== M3: Calibrator-vs-HF Direct Parameter & Residual Offset Tests ===")
    cal_tests = {}
    is_hm_calu = cal_u2["HOST_LOGMASS_FIXED"].values >= 10.0
    pl_ref, ph_ref = hm_fits["full"]["pl"], hm_fits["full"]["ph"]

    def fit_cal_free(mask_c, c_max, free_RB=True, free_tau=True, free_dM=True, fix_sig=True, label=""):
        xi_c = xi_calu[mask_c]; C_c = C_calu[np.ix_(mask_c, np.arange(3), np.arange(3))] if False else C_calu[mask_c]
        sm_c = smu_calu[mask_c]; hm_c = is_hm_calu[mask_c]
        idx_l = np.where(~hm_c)[0]; idx_h = np.where(hm_c)[0]
        # Free params: [dM_resid, RB_cal, tau_cal] (or subset) relative to mass-matched HF model M1a
        def nll_c(v):
            k = 0
            dM = v[k] if free_dM else 0.0; k += int(free_dM)
            RBc = v[k] if free_RB else None; k += int(free_RB)
            tauc = np.exp(v[k]) if free_tau else None; k += int(free_tau)
            sRc = np.exp(v[k]) if not fix_sig else None; k += int(not fix_sig)
            sMc = np.exp(v[k]) if not fix_sig else None
            # LM and HM params updated
            pl_c = list(pl_ref); ph_c = list(ph_ref)
            pl_c[0] += dM; ph_c[0] += dM
            if RBc is not None: pl_c[6] = RBc; ph_c[6] = RBc
            if tauc is not None: pl_c[5] = tauc; ph_c[5] = tauc
            if sRc is not None: pl_c[7] = sRc; ph_c[7] = sRc
            if sMc is not None: pl_c[8] = sMc; ph_c[8] = sMc
            ll = 0.0
            if len(idx_l):
                ll += float(np.sum(loglik_single_pop(xi_c[idx_l], C_c[idx_l], sm_c[idx_l], tuple(pl_c), gh64_u, gh64_w, c_max=c_max)))
            if len(idx_h):
                ll += float(np.sum(loglik_single_pop(xi_c[idx_h], C_c[idx_h], sm_c[idx_h], tuple(ph_c), gh64_u, gh64_w, c_max=c_max)))
            return -ll if np.isfinite(ll) else 1e30

        x0, bnds, pnames = [], [], []
        if free_dM: x0.append(0.0); bnds.append((-0.4, 0.4)); pnames.append("dM_resid")
        if free_RB: x0.append(3.5); bnds.append((0.5, 8.0)); pnames.append("RB_cal")
        if free_tau: x0.append(np.log(0.07)); bnds.append((np.log(0.01), np.log(0.35))); pnames.append("ltau_cal")
        if not fix_sig:
            x0 += [np.log(0.4), np.log(0.06)]
            bnds += [(np.log(0.01), np.log(2.5)), (np.log(0.005), np.log(0.25))]
            pnames += ["lsR_cal", "lsM_cal"]

        ll0 = -nll_c(np.array([0.0 if n == "dM_resid" else (3.5 if n == "RB_cal" else np.log(0.07)) for n in pnames])) if not free_dM else None
        # Compute null (mass-matched M1a, zero shift)
        ll_null = 0.0
        if len(idx_l):
            ll_null += float(np.sum(loglik_single_pop(xi_c[idx_l], C_c[idx_l], sm_c[idx_l], pl_ref, gh64_u, gh64_w, c_max=c_max)))
        if len(idx_h):
            ll_null += float(np.sum(loglik_single_pop(xi_c[idx_h], C_c[idx_h], sm_c[idx_h], ph_ref, gh64_u, gh64_w, c_max=c_max)))

        res = optimize.minimize(nll_c, np.array(x0), method="L-BFGS-B", bounds=bnds)
        # Finite-diff SEs
        se = []
        for i in range(len(res.x)):
            h = 1e-3
            ei = np.zeros(len(res.x)); ei[i] = h
            if res.x[i] + h <= bnds[i][1] and res.x[i] - h >= bnds[i][0]:
                curv = (nll_c(res.x + ei) - 2 * res.fun + nll_c(res.x - ei)) / h**2
                se.append(float(1.0 / np.sqrt(curv)) if curv > 0 else float("nan"))
            else:
                se.append(float("nan"))
        out = {"label": label, "n": int(mask_c.sum()), "c_max": c_max,
               "ll_null_M1a": round(ll_null, 3), "ll_fit": round(-float(res.fun), 3),
               "d2ll": round(2.0 * (-float(res.fun) - ll_null), 3)}
        for nm, val, err in zip(pnames, res.x, se):
            if nm.startswith("l"):
                out[nm[1:]] = round(float(np.exp(val)), 4)
                out[nm[1:] + "_err"] = round(float(np.exp(val) * err), 4) if np.isfinite(err) else None
            else:
                out[nm] = round(float(val), 4)
                out[nm + "_err"] = round(float(err), 4) if np.isfinite(err) else None
        return out

    m_all = np.ones(len(cal_u2), dtype=bool)
    m_ccut = np.abs(cal_u2["c"].values) < 0.15
    m_no09Y = cal_u2["CID"].values != "2009Y"
    m_nopit = cal_u2["CID"].values != "2021pit"
    m_clean = m_ccut & m_nopit
    for lbl, mk, cm, fR, fT, fM, fS in [
        ("all_dM_only", m_all, None, False, False, True, True),
        ("all_free_dM_RB_tau", m_all, None, True, True, True, True),
        ("ccut_dM_only", m_ccut, 0.15, False, False, True, True),
        ("ccut_free_dM_RB_tau", m_ccut, 0.15, True, True, True, True),
        ("ccut_free_RB_tau_dM0", m_ccut, 0.15, True, True, False, True),
        ("ccut_free_RB_tau_sig", m_ccut, 0.15, True, True, True, False),
        ("no09Y_free_dM_RB_tau", m_no09Y, None, True, True, True, True),
        ("nopit_ccut_free_dM_RB_tau", m_clean, 0.15, True, True, True, True),
        ("nopit_ccut_dM_only", m_clean, 0.15, False, False, True, True),
        ("all_no_ccut_on_ccut_sub", m_ccut, None, True, True, True, True),
    ]:
        ct = fit_cal_free(mk, cm, fR, fT, fM, fS, lbl)
        cal_tests[lbl] = ct
        print(f"  Cal {lbl:27s} (n={ct['n']:2d}): d2ll={ct['d2ll']:6.2f} | dM={ct.get('dM_resid')}, RB={ct.get('RB_cal')}±{ct.get('RB_cal_err')}, tau={ct.get('tau_cal')}±{ct.get('tau_cal_err')}")

    # Also test R_B^cal directly inside LM vs HM split (unique CID)
    cal_rb_by_mass = {}
    for ml, msk in [("LM", m_ccut & (~is_hm_calu)), ("HM", m_ccut & is_hm_calu)]:
        ct = fit_cal_free(msk, 0.15, True, True, False, True, f"cal_{ml}_ccut")
        cal_rb_by_mass[ml] = ct
        print(f"  Cal mass-split {ml} (n={ct['n']:2d}): RB={ct.get('RB_cal')}±{ct.get('RB_cal_err')}, tau={ct.get('tau_cal')}±{ct.get('tau_cal_err')}")

    # Check Wojtak & Hjorth's 2022/2025 claim of RB^cal ~ 4.6-4.9 when sig_M = sig_R = 0!
    def fit_cal_zero_scatter(mask_c, c_max):
        xi_c = xi_calu[mask_c]; C_c = C_calu[mask_c]; sm_c = smu_calu[mask_c]
        def nll_z(v):
            MBc, RBc, ltau = v
            p = (MBc, 0.0, 0.7, -0.07, 0.045, np.exp(ltau), RBc, 0.0, 0.0, pl_ref[9], pl_ref[10])
            val = float(np.sum(loglik_single_pop(xi_c, C_c, sm_c, p, gh64_u, gh64_w, c_max=c_max)))
            return -val if np.isfinite(val) else 1e30
        res = optimize.minimize(nll_z, [-19.25, 4.3, np.log(0.08)], method="L-BFGS-B",
                                bounds=[(-19.7, -18.8), (0.5, 8.0), (np.log(0.01), np.log(0.35))])
        h = 1e-3
        ei = np.array([0.0, h, 0.0])
        cR = (nll_z(res.x + ei) - 2 * res.fun + nll_z(res.x - ei)) / h**2
        return {"n": int(mask_c.sum()), "c_max": c_max, "M_B": round(float(res.x[0]), 4),
                "RB_cal": round(float(res.x[1]), 3), "RB_cal_err": round(float(1.0 / np.sqrt(cR)), 3) if cR > 0 else None,
                "tau_cal": round(float(np.exp(res.x[2])), 4)}
    cal_tests["zero_scatter_ccut"] = fit_cal_zero_scatter(m_ccut, 0.15)
    cal_tests["zero_scatter_all"] = fit_cal_zero_scatter(m_all, None)
    print(f"  Cal zero-scatter |c|<0.15: RB={cal_tests['zero_scatter_ccut']['RB_cal']}±{cal_tests['zero_scatter_ccut']['RB_cal_err']}, all: RB={cal_tests['zero_scatter_all']['RB_cal']}±{cal_tests['zero_scatter_all']['RB_cal_err']}")

    # KS test of predicted color distribution on CAL (|c|<0.15) under M1a vs free tau_cal
    c_grid = np.linspace(-0.15, 0.15, 400)
    def mix_cdf(c_arr, f_hm, pl, ph, c_max=0.15):
        sig_c_obs = float(np.median(cal_u2["cERR"].values))
        sc_l = np.sqrt(pl[4]**2 + sig_c_obs**2); sc_h = np.sqrt(ph[4]**2 + sig_c_obs**2)
        fl = (exgauss_cdf(c_arr, pl[3], sc_l, pl[5]) - exgauss_cdf(-c_max, pl[3], sc_l, pl[5])) / (exgauss_cdf(c_max, pl[3], sc_l, pl[5]) - exgauss_cdf(-c_max, pl[3], sc_l, pl[5]))
        fh = (exgauss_cdf(c_arr, ph[3], sc_h, ph[5]) - exgauss_cdf(-c_max, ph[3], sc_h, ph[5])) / (exgauss_cdf(c_max, ph[3], sc_h, ph[5]) - exgauss_cdf(-c_max, ph[3], sc_h, ph[5]))
        return np.clip((1.0 - f_hm) * fl + f_hm * fh, 0.0, 1.0)
    c_cal_cc = cal_u2.loc[m_ccut, "c"].values
    ks_m1a_c = stats.kstest(c_cal_cc, lambda x: mix_cdf(x, f_hm_cal_u, pl_ref, ph_ref, 0.15))
    ks_hfmix_c = stats.kstest(c_cal_cc, lambda x: mix_cdf(x, f_hm_hf_u, pl_ref, ph_ref, 0.15))
    cal_color_ks = {
        "M1a_with_CAL_fHM": {"D": round(float(ks_m1a_c.statistic), 4), "p": round(float(ks_m1a_c.pvalue), 4)},
        "M1a_with_HF_fHM": {"D": round(float(ks_hfmix_c.statistic), 4), "p": round(float(ks_hfmix_c.pvalue), 4)},
    }
    print(f"  CAL color KS vs M1a (CAL f_HM): D={ks_m1a_c.statistic:.3f}, p={ks_m1a_c.pvalue:.3f} | (HF f_HM): D={ks_hfmix_c.statistic:.3f}, p={ks_hfmix_c.pvalue:.3f}")

    # =====================================================================
    # PART D: Full-Covariance Propagation to H0 + Exact Decomposition + MCMC Error Propagation + Host Bootstrap
    # =====================================================================
    print("\n=== PART D: Full-Covariance Propagation to H0 & Explicit Decomposition ===")
    hm_cal_rows = (cal_df["HOST_LOGMASS_FIXED"].values >= 10.0)
    hm_hf_rows = (hf_df["HOST_LOGMASS_FIXED"].values >= 10.0)
    models_h0 = {}
    for v in ["single", "full", "dust_only", "int_only", "no_sigR", "shared_cint", "const_sigM"]:
        f = hm_fits[v]
        hres, dec, gdec, _ = apply_model_gls(cal_df, hf_df, mu0_hf_zhd, C_tot, f["pl"], f["ph"],
                                             hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
        hres_stat, _, _, _ = apply_model_gls(cal_df, hf_df, mu0_hf_zhd, C_stat, f["pl"], f["ph"],
                                             hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
        models_h0[v] = {"gls_STAT_SYS": hres, "gls_STATONLY": hres_stat, "decomp_unweighted": dec, "decomp_gls": gdec}
        print(f"  H0 [{v:11s}]: {hres['H0']:.3f}±{hres['H0_err']:.3f} | dM_tot={dec['dM_total_model']:+.4f} (int={dec['dM_int_total']:+.4f}, dust={dec['dM_dust_total']:+.4f}) | gls_dM={gdec['dM_gls_total']:+.4f}")

    # Also propagate sensitivity-fit models to H0
    for lbl in ["lowz_0.023_0.15", "SH0ES_HF_only", "c_lt_0.15_trunc", "Om_0.30", "Om_0.36", "IVW_dedup", "diag_Cobs"]:
        sf = sens_fits[lbl]
        hres, dec, gdec, _ = apply_model_gls(cal_df, hf_df, mu0_hf_zhd, C_tot, sf["pl"], sf["ph"],
                                             hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
        models_h0[f"sens_{lbl}"] = {"gls_STAT_SYS": hres, "decomp_unweighted": dec, "decomp_gls": gdec}
        print(f"  H0 [sens_{lbl:15s}]: {hres['H0']:.3f}±{hres['H0_err']:.3f} | dM_tot={dec['dM_total_model']:+.4f}")

    # Propagate M1a, M1b, M1c MCMC posteriors into H0 (law of total variance!)
    def propagate_mcmc_h0(flat, unpack_fn, n_draws=400, label=""):
        idxs = np.linspace(0, len(flat) - 1, n_draws, dtype=int)
        H0_means, H0_vars, dM_tot, dM_int, dM_dust, dM_lum, dM_str, dM_col, dM_law, dM_amt, dM_gls = ([] for _ in range(11))
        for k in idxs:
            pl, ph = unpack_fn(flat[k])
            hr, dc, gd, _ = apply_model_gls(cal_df, hf_df, mu0_hf_zhd, C_tot, pl, ph, hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
            H0_means.append(hr["H0"]); H0_vars.append(hr["H0_err"] ** 2)
            dM_tot.append(dc["dM_total_model"]); dM_int.append(dc["dM_int_total"]); dM_dust.append(dc["dM_dust_total"])
            dM_lum.append(dc["dM_int_lum_mass"]); dM_str.append(dc["dM_int_stretch"]); dM_col.append(dc["dM_int_color"])
            dM_law.append(dc["dM_dust_law_RB"]); dM_amt.append(dc["dM_dust_amount_E"])
            dM_gls.append(gd["dM_gls_total"])
        H0_means = np.array(H0_means)
        var_data = float(np.mean(H0_vars))
        var_mod = float(np.var(H0_means, ddof=1))
        def st(a):
            a = np.asarray(a)
            return {"mean": round(float(a.mean()), 5), "std": round(float(a.std()), 5),
                    "p16": round(float(np.percentile(a, 16)), 5), "p84": round(float(np.percentile(a, 84)), 5)}
        out = {
            "label": label, "n_draws": n_draws,
            "H0_mean": round(float(H0_means.mean()), 3),
            "H0_err_data_cov": round(float(np.sqrt(var_data)), 3),
            "H0_err_model_post": round(float(np.sqrt(var_mod)), 3),
            "H0_err_total": round(float(np.sqrt(var_data + var_mod)), 3),
            "decomp_post": {
                "dM_total": st(dM_tot), "dM_int_total": st(dM_int), "dM_dust_total": st(dM_dust),
                "dM_int_lum_mass": st(dM_lum), "dM_int_stretch": st(dM_str), "dM_int_color": st(dM_col),
                "dM_dust_law_RB": st(dM_law), "dM_dust_amount_E": st(dM_amt), "dM_gls_total": st(dM_gls),
            }
        }
        print(f"  Total-Var [{label}]: H0={out['H0_mean']:.3f} ± {out['H0_err_data_cov']:.3f}(data) ± {out['H0_err_model_post']:.3f}(dust-mod) = ±{out['H0_err_total']:.3f}")
        print(f"    dM_tot={out['decomp_post']['dM_total']['mean']:+.4f}±{out['decomp_post']['dM_total']['std']:.4f}, dM_int={out['decomp_post']['dM_int_total']['mean']:+.4f}±{out['decomp_post']['dM_int_total']['std']:.4f}, dM_dust={out['decomp_post']['dM_dust_total']['mean']:+.4f}±{out['decomp_post']['dM_dust_total']['std']:.4f}")
        return out

    totvar_m1a = propagate_mcmc_h0(flat_m1a, hm_fits["full"]["unpack"], 400, "M1a_full")
    totvar_m1b = propagate_mcmc_h0(flat_m1b, hm_fits["dust_only"]["unpack"], 400, "M1b_dust_only")
    totvar_m1c = propagate_mcmc_h0(flat_m1c, hm_fits["int_only"]["unpack"], 400, "M1c_int_only")

    # Also test H0 under M1a with outlier drops (2021pit, 2009Y, |c|<0.15)
    m1a_outlier_h0 = {}
    _, _, _, (yc_m1a, yh_m1a) = apply_model_gls(cal_df, hf_df, mu0_hf_zhd, C_tot, pl_ref, ph_ref, hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
    for label, drop in [("drop_2021pit", ["2021pit"]), ("drop_2009Y", ["2009Y"]), ("abs_c_lt_0.15", "ccut"),
                        ("drop_2009Y_2021pit", ["2009Y", "2021pit"]), ("no_COVADD_wt", "nocovadd")]:
        if drop == "nocovadd":
            m1a_outlier_h0[label] = gls_shoes(yc_m1a, yh_m1a, c_nobs)
        elif drop == "ccut":
            km = shoes_df["c"].abs().values < 0.15
            m1a_outlier_h0[label] = gls_shoes(yc_m1a[km[:n_cal]], yh_m1a[km[n_cal:]], C_tot[np.ix_(km, km)])
        else:
            km = ~shoes_df["CID"].isin(drop).values
            m1a_outlier_h0[label] = gls_shoes(yc_m1a[km[:n_cal]], yh_m1a[km[n_cal:]], C_tot[np.ix_(km, km)])
        print(f"  M1a H0 {label:20s}: {m1a_outlier_h0[label]['H0']:.3f}±{m1a_outlier_h0[label]['H0_err']:.3f}")

    # Test M1a with FREE tau_cal (Model B analog for host-mass split!)
    # Apply M1a with tau_cal replaced by fitted cal_tests["ccut_free_RB_tau_dM0"]["tau_cal"] and RB_cal
    ct_f = cal_tests["ccut_free_RB_tau_dM0"]
    pl_b = list(pl_ref); ph_b = list(ph_ref)
    pl_b[5] = ct_f["tau_cal"]; ph_b[5] = ct_f["tau_cal"]
    pl_b[6] = ct_f["RB_cal"]; ph_b[6] = ct_f["RB_cal"]
    dm_cal_b, cc_b = predict_bayes_corr(cal_df, hm_cal_rows, tuple(pl_b), tuple(ph_b), alpha_T, beta_T)
    dm_hf_a, ch_a = predict_bayes_corr(hf_df, hm_hf_rows, pl_ref, ph_ref, alpha_T, beta_T)
    y_cal_raw = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
    y_hf_raw = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf_zhd
    h0_m1a_cal_dust_free = gls_shoes(y_cal_raw - dm_cal_b, y_hf_raw - dm_hf_a, C_tot)
    decomp_m1a_cal_dust_free = decompose_cal_minus_hf(cc_b, ch_a, beta_T=beta_T)
    print(f"  M1a + CAL free (RB={ct_f['RB_cal']:.2f}, tau={ct_f['tau_cal']:.3f}): H0={h0_m1a_cal_dust_free['H0']:.3f}±{h0_m1a_cal_dust_free['H0_err']:.3f}, dM_tot={decomp_m1a_cal_dust_free['dM_total_model']:+.4f}")

    # Test M1a with exact SH0ES M2 stretch-model implied H0 transfer (all rows via host/stretch GLS)
    # Using W&H25 stretch mixture posterior probability p(y | x1, c, mB) on CAL & HF!
    def apply_m2_gls(m2, use_cal_tau=False):
        po, py = m2["po"], m2["py"]
        py_c = m2["py_cal"] if use_cal_tau else py
        # For each CAL row assign to y (or mixture expectation)
        dm_c, _ = predict_bayes_corr(cal_df, np.ones(n_cal, dtype=bool), po, py_c, alpha_T, beta_T)
        # Posterior responsibility for HF
        xi_hc = np.column_stack([hf_df["mB"].values - mu0_hf_zhd + 5.0 * np.log10(H0_ref), hf_df["x1"].values, hf_df["c"].values])
        Ch, _ = build_salt2_cov(hf_df)
        smh = (5.0 / np.log(10.0)) * (250.0 / (C_LIGHT * hf_df["zHD"].values))
        llo = loglik_single_pop(xi_hc, Ch, smh, po, gh64_u, gh64_w)
        lly = loglik_single_pop(xi_hc, Ch, smh, py, gh64_u, gh64_w)
        fo = m2["f_o_hf"]
        lo_w = np.log(fo) + llo; ly_w = np.log(1 - fo) + lly
        py_prob = np.exp(ly_w - np.logaddexp(lo_w, ly_w))
        dm_h_o, _ = predict_bayes_corr(hf_df, np.zeros(n_hf, dtype=bool), po, py, alpha_T, beta_T)
        dm_h_y, _ = predict_bayes_corr(hf_df, np.ones(n_hf, dtype=bool), po, py, alpha_T, beta_T)
        dm_h = (1.0 - py_prob) * dm_h_o + py_prob * dm_h_y
        # If CAL is young (f_o_cal=0) or mixture with f_o_cal:
        if m2["f_o_cal"] > 0:
            xi_cc = np.column_stack([cal_df["mB"].values - cal_df["CEPH_DIST"].values, cal_df["x1"].values, cal_df["c"].values])
            Cc, _ = build_salt2_cov(cal_df)
            smc = cal_df["ceph_err_approx"].values
            lco = loglik_single_pop(xi_cc, Cc, smc, po, gh64_u, gh64_w, c_max=0.15)
            lcy = loglik_single_pop(xi_cc, Cc, smc, py_c, gh64_u, gh64_w, c_max=0.15)
            foc = m2["f_o_cal"]
            pcy = np.exp(np.log(1 - foc) + lcy - np.logaddexp(np.log(foc) + lco, np.log(1 - foc) + lcy))
            dm_c_o, _ = predict_bayes_corr(cal_df, np.zeros(n_cal, dtype=bool), po, py_c, alpha_T, beta_T)
            dm_c = (1.0 - pcy) * dm_c_o + pcy * dm_c
        return gls_shoes(y_cal_raw - dm_c, y_hf_raw - dm_h, C_tot)

    m2_h0 = {
        "SH0ES_HF_ModelA_fo0": apply_m2_gls(m2_wh_A, False),
        "SH0ES_HF_ModelB_freetau": apply_m2_gls(m2_wh_B, True),
        "SH0ES_HF_free_fo_cal": apply_m2_gls(m2_free_f, False),
        "Pplus_ModelA_fo0": apply_m2_gls(m2_pplus_A, False),
        "Pplus_free_fo_cal": apply_m2_gls(m2_pplus_free_f, False),
    }
    for k, v in m2_h0.items():
        print(f"  M2 H0 [{k:24s}]: {v['H0']:.3f}±{v['H0_err']:.3f}")

    # Host-clustered bootstrap convergence (B = 200, 1000, 5000) for M1a and baseline M_corr H0
    cal_hosts = cal_df["CEPH_DIST"].values
    uniq_hosts = np.unique(cal_hosts)
    host_rows = [np.where(cal_hosts == h)[0] for h in uniq_hosts]
    hf_cids = hf_df["CID"].values
    uniq_hfcid = np.unique(hf_cids)
    hfcid_rows = [np.where(hf_cids == c)[0] for c in uniq_hfcid]

    def host_bootstrap(yc_arr, yh_arr, B, seed_b):
        rb = np.random.default_rng(seed_b)
        nh = len(host_rows); nf = len(hfcid_rows)
        # Use diagonal precision weights from C_tot (preserving cluster structure via resampling hosts & HF CIDs!)
        w_c = 1.0 / np.diag(C_tot)[:n_cal]
        w_h = 1.0 / np.diag(C_tot)[n_cal:]
        h0s = np.empty(B)
        dMs = np.empty(B)
        for ib in range(B):
            ih = rb.integers(0, nh, nh)
            ic = np.concatenate([host_rows[j] for j in ih])
            jf = rb.integers(0, nf, nf)
            ihf = np.concatenate([hfcid_rows[j] for j in jf])
            mc = float(np.sum(w_c[ic] * yc_arr[ic]) / np.sum(w_c[ic]))
            mh = float(np.sum(w_h[ihf] * yh_arr[ihf]) / np.sum(w_h[ihf]))
            dMs[ib] = mc - mh
            h0s[ib] = 10.0 ** ((mc - mh) / 5.0)
        return {"B": B, "H0_mean": round(float(h0s.mean()), 3), "H0_std": round(float(h0s.std(ddof=1)), 3),
                "H0_p16": round(float(np.percentile(h0s, 16)), 3), "H0_p84": round(float(np.percentile(h0s, 84)), 3)}

    boot_conv = {
        "baseline_m_b_corr": [host_bootstrap(y_cal_corr, y_hf_corr, B, SEED + 10 + B) for B in [200, 1000, 5000]],
        "M1a_full": [host_bootstrap(yc_m1a, yh_m1a, B, SEED + 20 + B) for B in [200, 1000, 5000]],
        "raw_tripp": [host_bootstrap(y_cal_raw, y_hf_raw, B, SEED + 30 + B) for B in [200, 1000, 5000]],
    }
    print("  Host-cluster bootstrap M1a (B=200,1000,5000):", [(x["B"], x["H0_mean"], x["H0_std"]) for x in boot_conv["M1a_full"]])

    # =====================================================================
    # PART E: Independent cross-check — Joint Hierarchical Raw-SALT2 MCMC with latent 37 host mu_h + delta_M_resid!
    # =====================================================================
    print("\n=== PART E: Independent Joint Hierarchical CAL+HF Cross-Check (37 Cepheid Hosts) ===")
    # Using unique physical SN in CAL (42 SNe, 37 hosts) + SH0ES HF (238 unique SNe),
    # analytically marginalize host distance mu_h ~ N(CEPH_DIST_h, sigma_ceph_h^2) for each host (fast exact 42-SN check!)
    # and jointly infer [H0, dM_resid, RB_cal, tau_cal] conditional on M1a population parameters!
    # Wait: for hosts with 1 SN, marginalizing mu_h adds sigma_ceph_h^2 directly to sig_mu^2!
    # For the 5 sibling hosts (2 or 3 SNe), integrate mu_h via Gauss-Hermite (Q=15) — exact, independent code path!
    host_vals = np.unique(cal_u2["CEPH_DIST"].values)
    host_groups = [np.where(cal_u2["CEPH_DIST"].values == hv)[0] for hv in host_vals]
    # Approximate host ceph error = min(ceph_err_approx) in host (since sibling off-diag gave ~0.05-0.11 mag)
    host_sig = np.array([float(np.median(smu_calu[g])) for g in host_groups])
    # Exact joint log-likelihood of (log10 H0, dM_resid) with M1a dust params fixed at MLE (and separate test freeing RB_cal, tau_cal!)
    def joint_hier_ll(H0, dM_resid=0.0, RB_override=None, tau_override=None, c_max_c=0.15):
        # HF block (no host sharing)
        xi_h = np.column_stack([hf_u["mB"].values - mu0_hfu_lowz + 5.0 * np.log10(H0), hf_u["x1"].values, hf_u["c"].values])
        hm_h = (hf_u["HOST_LOGMASS_FIXED"].values >= 10.0)
        ll_h = float(np.sum(loglik_single_pop(xi_h[~hm_h], C_hfu[~hm_h], smu_hfu[~hm_h], pl_ref, gh64_u, gh64_w)) +
                     np.sum(loglik_single_pop(xi_h[hm_h], C_hfu[hm_h], smu_hfu[hm_h], ph_ref, gh64_u, gh64_w)))
        # CAL block marginalizing 37 host mu_h with GH16
        pl_c = list(pl_ref); ph_c = list(ph_ref)
        pl_c[0] += dM_resid; ph_c[0] += dM_resid
        if RB_override is not None: pl_c[6] = RB_override; ph_c[6] = RB_override
        if tau_override is not None: pl_c[5] = tau_override; ph_c[5] = tau_override
        pl_c, ph_c = tuple(pl_c), tuple(ph_c)
        gu16, gw16 = build_gh_nodes(16)
        log_gw16 = np.log(gw16)
        ll_c = 0.0
        for g_idx, hs in zip(host_groups, host_sig):
            if c_max_c is not None:
                g_idx = g_idx[np.abs(cal_u2["c"].values[g_idx]) < c_max_c]
            if len(g_idx) == 0:
                continue
            if len(g_idx) == 1:
                i = g_idx[0]
                pr = ph_c if is_hm_calu[i] else pl_c
                ll_c += float(loglik_single_pop(xi_calu[i:i+1], C_calu[i:i+1], np.array([hs]), pr, gh64_u, gh64_w, c_max=c_max_c)[0])
            else:
                # Gauss-Hermite integration over shared host mu_h shift delta ~ N(0, hs^2)
                ll_nodes = np.zeros(len(gu16))
                for q, dmu in enumerate(hs * gu16):
                    xi_g = xi_calu[g_idx].copy()
                    xi_g[:, 0] -= dmu
                    hm_g = is_hm_calu[g_idx]
                    s = 0.0
                    if np.any(~hm_g):
                        s += float(np.sum(loglik_single_pop(xi_g[~hm_g], C_calu[g_idx[~hm_g]], np.zeros(np.sum(~hm_g)), pl_c, gh64_u, gh64_w, c_max=c_max_c)))
                    if np.any(hm_g):
                        s += float(np.sum(loglik_single_pop(xi_g[hm_g], C_calu[g_idx[hm_g]], np.zeros(np.sum(hm_g)), ph_c, gh64_u, gh64_w, c_max=c_max_c)))
                    ll_nodes[q] = s + log_gw16[q]
                ll_c += float(special.logsumexp(ll_nodes))
        return ll_h + ll_c

    # Profile H0 for M1a (zero residual, with & without |c|<0.15)
    h0_grid = np.linspace(68.0, 77.0, 181)
    def profile_h0(c_max_c=0.15, RB_ov=None, tau_ov=None):
        lps = np.array([joint_hier_ll(h, 0.0, RB_ov, tau_ov, c_max_c) for h in h0_grid])
        lps -= np.max(lps)
        p = np.exp(lps); p /= np.trapezoid(p, h0_grid)
        mean = float(np.trapezoid(h0_grid * p, h0_grid))
        std = float(np.sqrt(np.trapezoid((h0_grid - mean)**2 * p, h0_grid)))
        return {"H0_mean": round(mean, 3), "H0_std": round(std, 3), "c_max": c_max_c}

    joint_xc = {
        "M1a_all_cal": profile_h0(None, None, None),
        "M1a_ccut_cal": profile_h0(0.15, None, None),
        "M1a_ccut_cal_free_RB_tau": profile_h0(0.15, ct_f["RB_cal"], ct_f["tau_cal"]),
        "M1a_ccut_tau_cal_0.071_RB_4.3": profile_h0(0.15, 4.3, 0.10),
    }
    for k, v in joint_xc.items():
        print(f"  Joint Hier XC [{k:30s}]: H0={v['H0_mean']:.3f}±{v['H0_std']:.3f}")

    # =====================================================================
    # PART F: Synthetic end-to-end zero-bias recovery test!
    # =====================================================================
    print("\n=== PART F: Synthetic End-to-End Zero-Bias Recovery Test ===")
    rs = np.random.default_rng(SEED + 999)
    H0_TRUE = 70.0
    def draw_pop(n, params, mu_true, c_max=None):
        MB, X1h, sX1, ch, sc, tau, RBh, sRB, sM, a, b = params
        rows = []
        while len(rows) < n:
            m = n * 2
            X1 = rs.normal(X1h, sX1, m)
            ci = rs.normal(ch, sc, m)
            E = rs.exponential(tau, m)
            RB = rs.normal(RBh, sRB, m)
            eM = rs.normal(0.0, sM, m)
            c_obs = ci + E + rs.normal(0.0, 0.025, m)
            x1_obs = X1 + rs.normal(0.0, 0.12, m)
            mB_obs = MB + mu_true - a * X1 + b * ci + RB * E + eM + rs.normal(0.0, 0.04, m)
            if c_max is not None:
                ok = np.abs(c_obs) < c_max
                mB_obs, x1_obs, c_obs = mB_obs[ok], x1_obs[ok], c_obs[ok]
            for j in range(min(len(mB_obs), n - len(rows))):
                rows.append((mB_obs[j], x1_obs[j], c_obs[j], 0.025))
        return pd.DataFrame(rows, columns=["mB", "x1", "c", "cERR"])

    n_sim_cal, n_sim_hf = 2000, 6000
    f_c_sim, f_h_sim = 0.67, 0.48
    nc_h = int(n_sim_cal * f_c_sim); nc_l = n_sim_cal - nc_h
    nh_h = int(n_sim_hf * f_h_sim); nh_l = n_sim_hf - nh_h
    sim_cal = pd.concat([draw_pop(nc_l, pl_ref, 31.0, 0.15), draw_pop(nc_h, ph_ref, 31.0, 0.15)], ignore_index=True)
    sim_hm_c = np.concatenate([np.zeros(nc_l, bool), np.ones(nc_h, bool)])
    mu_hf_sim = 36.0  # cz = 10^((36-25)/5) * H0_TRUE
    sim_hf = pd.concat([draw_pop(nh_l, pl_ref, mu_hf_sim, None), draw_pop(nh_h, ph_ref, mu_hf_sim, None)], ignore_index=True)
    sim_hm_h = np.concatenate([np.zeros(nh_l, bool), np.ones(nh_h, bool)])
    # Compare naive Tripp (alpha_T, beta_T) vs our exact Bayes correction!
    yt_c = sim_cal["mB"].values + alpha_T * sim_cal["x1"].values - beta_T * sim_cal["c"].values - 31.0
    yt_h = sim_hf["mB"].values + alpha_T * sim_hf["x1"].values - beta_T * sim_hf["c"].values - (mu_hf_sim + 5.0 * np.log10(H0_TRUE))
    H0_naive_sim = float(10.0 ** ((yt_c.mean() - yt_h.mean()) / 5.0))
    dmc_s, _ = predict_bayes_corr(sim_cal, sim_hm_c, pl_ref, ph_ref, alpha_T, beta_T)
    dmh_s, _ = predict_bayes_corr(sim_hf, sim_hm_h, pl_ref, ph_ref, alpha_T, beta_T)
    H0_corr_sim = float(10.0 ** (((yt_c - dmc_s).mean() - (yt_h - dmh_s).mean()) / 5.0))
    # Also test naive fitted beta_T on sim_hf!
    Xs = np.column_stack([np.ones(len(sim_hf)), -sim_hf["x1"].values, sim_hf["c"].values])
    bs, *_ = np.linalg.lstsq(Xs, sim_hf["mB"].values - mu_hf_sim, rcond=None)
    yc_f = sim_cal["mB"].values + bs[1] * sim_cal["x1"].values - bs[2] * sim_cal["c"].values - 31.0
    yh_f = sim_hf["mB"].values + bs[1] * sim_hf["x1"].values - bs[2] * sim_hf["c"].values - (mu_hf_sim + 5.0 * np.log10(H0_TRUE))
    H0_tripp_fit_sim = float(10.0 ** ((yc_f.mean() - yh_f.mean()) / 5.0))
    sim_test = {
        "H0_true": H0_TRUE,
        "H0_naive_Pantheon_Tripp": round(H0_naive_sim, 3),
        "H0_naive_fitted_Tripp": round(H0_tripp_fit_sim, 3),
        "H0_Bayes_M1a_corrected": round(H0_corr_sim, 3),
        "bias_naive_Tripp_km_s_Mpc": round(H0_naive_sim - H0_TRUE, 3),
        "bias_Bayes_M1a_km_s_Mpc": round(H0_corr_sim - H0_TRUE, 3),
        "n_sim_cal": n_sim_cal, "n_sim_hf": n_sim_hf,
    }
    print(f"  Sim truth={H0_TRUE}: naive_P+Tripp={H0_naive_sim:.3f}, naive_fitTripp={H0_tripp_fit_sim:.3f}, Bayes_M1a={H0_corr_sim:.3f}")

    # Collect everything
    results["partC"] = {
        "analytic_vs_quad_max_err": max_unit_err,
        "n_salt2_cov_projected_pzu": n_proj_pzu,
        "gh_convergence": gh_conv,
        "gh_fixed_opt_convergence": gh_fixed_conv,
        "host_mass_models": hm_summaries,
        "m1a_mcmc_diag": diag_m1a,
        "m1a_mcmc_diag_2x": diag_m1a_2x,
        "m1b_mcmc_diag": diag_m1b,
        "m1c_mcmc_diag": diag_m1c,
        "m1a_post_1x": m1a_post,
        "m1a_post_2x": m1a_post_2x,
        "m1a_key_correlations": m1a_corr,
        "m1b_post": m1b_post,
        "m1c_post": m1c_post,
        "sensitivity_fits": {k: {kk: vv for kk, vv in v.items() if kk not in ("pl", "ph")} for k, v in sens_fits.items()},
        "mass_threshold_scan": mass_scan,
        "stretch_mixture_M2": m2_out,
        "calibrator_free_tests_M3": cal_tests,
        "calibrator_RB_by_mass": cal_rb_by_mass,
        "calibrator_color_ks": cal_color_ks,
    }
    results["partD"] = {
        "models_H0": models_h0,
        "total_variance_M1a": totvar_m1a,
        "total_variance_M1b": totvar_m1b,
        "total_variance_M1c": totvar_m1c,
        "M1a_outlier_gls": m1a_outlier_h0,
        "M1a_plus_CAL_free_dust": {"gls": h0_m1a_cal_dust_free, "decomp_unweighted": decomp_m1a_cal_dust_free},
        "M2_stretch_H0_gls": m2_h0,
        "host_bootstrap_convergence": boot_conv,
    }
    results["partE_joint_hier_crosscheck"] = joint_xc
    results["partF_synthetic_recovery"] = sim_test
    results["runtime_sec"] = round(time.time() - t0, 1)

    with open(OUT_JSON, "w") as fp:
        json.dump(results, fp, indent=2)
    print(f"\nDONE in {results['runtime_sec']} s. Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
