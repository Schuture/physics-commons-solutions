#!/usr/bin/env python3
"""Statistical models for urban scaling with zeros, heteroscedastic dispersion,
and spatial autocorrelation (PC-006728).

All likelihoods preserve y = 0 observations and work directly on raw counts
(or positive continuous values for GDP / road miles).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize
from scipy.special import gammaln, expit
from scipy.spatial import Delaunay
from scipy.spatial.distance import cdist
from scipy.stats import norm, kstest
from sklearn.cluster import KMeans


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def log1mexp(log_p):
    """Accurate log(1 - exp(log_p)) for log_p <= 0."""
    log_p = np.minimum(log_p, -1e-15)
    out = np.empty_like(log_p, dtype=float)
    mask = log_p < -np.log(2.0)
    out[mask] = np.log1p(-np.exp(log_p[mask]))
    out[~mask] = np.log(-np.expm1(log_p[~mask]))
    return out


def softplus(x, tau=0.0):
    if tau <= 0.0:
        return np.maximum(x, 0.0)
    t = x / tau
    return tau * np.where(t > 30.0, t, np.logaddexp(0.0, t))


def make_natural_spline_basis(z, K=5, knots=None, knot_mode="logspace"):
    """Natural cubic spline basis with K degrees of freedom (including intercept).

    Uses truncated power basis with natural linearity constraints beyond the
    boundary knots; returns (B, knots) where B has shape (n, K) and col 0 is 1.
    Default knot_mode="logspace" places knots evenly across [q01, q99] of log x
    so the heavy right tail (large cities) is resolved rather than forced linear.
    """
    z = np.asarray(z, dtype=float)
    if knots is None:
        if knot_mode == "quantile":
            knots = np.quantile(z, np.linspace(0.05, 0.95, K))
        else:
            zlo, zhi = float(np.quantile(z, 0.01)), float(np.quantile(z, 0.99))
            knots = np.linspace(zlo, zhi, K)
        if np.any(np.diff(knots) <= 1e-8):
            knots = np.linspace(z.min(), z.max(), K)
    knots = np.asarray(knots, dtype=float)
    k = len(knots)
    assert k >= 3
    t_last = knots[-1]
    t_prev = knots[-2]
    denom = t_last - t_prev

    def d_j(zz, t_j):
        return (np.maximum(zz - t_j, 0.0) ** 3 - np.maximum(zz - t_last, 0.0) ** 3) / (t_last - t_j)

    d_last = d_j(z, t_prev)
    cols = [np.ones_like(z), z]
    for j in range(k - 2):
        cols.append(d_j(z, knots[j]) - d_last)
    return np.column_stack(cols), knots


# ---------------------------------------------------------------------------
# Mean functions: return log(m0(z)) and number of parameters
# ---------------------------------------------------------------------------
MEAN_SPECS = {
    "iso": 1,            # c + z
    "power": 2,          # c + b*z
    "affine_pos": 2,     # log(exp(a) + exp(b)*x) = logaddexp(a, b + z + ln_x0)
    "threshold_hard": 2, # log(max(exp(b)*(x - exp(lc)), eta))
    "shifted_power": 3,  # log(exp(c0) + exp(c1 + b*z))
    "quadratic": 3,      # c + b1*z + b2*z^2
    "cubic": 4,          # c + b1*z + b2*z^2 + b3*z^3
    "piecewise": 4,      # c + b1*z + db*softplus(z - zc, tau)
    "rate_logistic": 4,  # z + log(r0 + (r1 - r0)*sigmoid((z - zc)/w))
}


def eval_log_mean(theta, z, ln_x0, spec, extra=None):
    """Evaluate log m0(z) for a given mean specification."""
    if spec == "iso":
        return theta[0] + z
    elif spec == "power":
        return theta[0] + theta[1] * z
    elif spec == "affine_pos":
        # m0(x) = exp(a) + exp(b)*x; parameterize using x/x0 so b is O(1)
        return np.logaddexp(theta[0], theta[1] + z)
    elif spec == "threshold_hard":
        # m0(x) = max(exp(b)*(x/x0 - exp(zc)), eta)
        eta = 1e-4 if extra is None else extra.get("eta", 1e-4)
        xc_rel = np.exp(np.clip(theta[1], -10.0, 10.0))
        val = np.exp(np.clip(theta[0], -20.0, 20.0)) * (np.exp(z) - xc_rel)
        return np.log(np.maximum(val, eta))
    elif spec == "shifted_power":
        return np.logaddexp(theta[0], theta[1] + theta[2] * z)
    elif spec == "quadratic":
        return theta[0] + theta[1] * z + theta[2] * z * z
    elif spec == "cubic":
        return theta[0] + theta[1] * z + theta[2] * z * z + theta[3] * z * z * z
    elif spec == "piecewise":
        tau = 0.0 if extra is None else extra.get("tau", 0.0)
        return theta[0] + theta[1] * z + theta[2] * softplus(z - theta[3], tau)
    elif spec == "rate_logistic":
        r0 = np.exp(np.clip(theta[0], -25.0, 25.0))
        r1 = np.exp(np.clip(theta[1], -25.0, 25.0))
        zc = theta[2]
        w = np.exp(np.clip(theta[3], -3.0, 3.0))
        s = expit((z - zc) / w)
        rate = r0 + (r1 - r0) * s
        return z + np.log(np.maximum(rate, 1e-18))
    elif spec.startswith("spline_"):
        B = extra["B"]
        return B @ theta
    else:
        raise ValueError(f"Unknown mean spec: {spec}")


def mean_nparams(spec, extra=None):
    if spec.startswith("spline_"):
        return int(spec.split("_")[1])
    return MEAN_SPECS[spec]


def default_mean_init(y, z, spec, extra=None):
    y_pos = np.maximum(y, 0.0)
    mu_tot = max(y_pos.mean(), 1e-4)
    c0 = np.log(mu_tot)
    if spec == "iso":
        # Exact optimal intercept for Poisson
        return np.array([np.log(max(y_pos.sum() / np.exp(z).sum(), 1e-12))])
    elif spec == "power":
        return np.array([c0 - 0.5, 1.1])
    elif spec == "affine_pos":
        return np.array([np.log(max(0.05 * mu_tot, 1e-4)), np.log(max(y_pos.sum() / np.exp(z).sum(), 1e-8))])
    elif spec == "threshold_hard":
        return np.array([np.log(max(y_pos.sum() / np.exp(z).sum(), 1e-8)), -0.5])
    elif spec == "shifted_power":
        return np.array([np.log(max(0.02 * mu_tot, 1e-5)), c0 - 0.5, 1.1])
    elif spec == "quadratic":
        return np.array([c0 - 0.5, 1.1, -0.05])
    elif spec == "cubic":
        return np.array([c0 - 0.5, 1.1, -0.05, 0.0])
    elif spec == "piecewise":
        zc = 0.0 if extra is None else extra.get("zc_init", 0.0)
        return np.array([c0 - 0.5, 1.1, 0.0, zc])
    elif spec == "rate_logistic":
        r_avg = np.log(max(y_pos.sum() / np.exp(z).sum(), 1e-10))
        return np.array([r_avg - 0.5, r_avg + 0.5, 0.5, np.log(0.7)])
    elif spec.startswith("spline_"):
        K = mean_nparams(spec)
        p = np.zeros(K)
        p[0] = c0 - 0.5
        p[1] = 1.0
        return p
    raise ValueError(spec)


# ---------------------------------------------------------------------------
# Log-PMFs / Log-PDFs
# ---------------------------------------------------------------------------
def logpmf_poisson(y, log_mu):
    log_mu = np.clip(log_mu, -30.0, 25.0)
    mu = np.exp(log_mu)
    return y * log_mu - mu - gammaln(y + 1.0)


def logpmf_nb_logr(y, log_mu, log_r):
    """Exact NB log-PMF given log(mu) and log(r), where Var = mu + mu^2 / r."""
    log_mu = np.clip(log_mu, -30.0, 25.0)
    log_r = np.clip(log_r, -10.0, 18.0)
    r = np.exp(log_r)
    mu = np.exp(log_mu)
    # log(r + mu) computed safely
    log_rm = np.logaddexp(log_r, log_mu)
    # r*log(r/(r+mu)) + y*log(mu/(r+mu))
    term_r = np.where(log_r - log_mu > 16.0, -mu + 0.5 * (mu * mu) / r, r * (log_r - log_rm))
    term_y = y * (log_mu - log_rm)
    # gammaln(y+r) - gammaln(r) for very large r uses Stirling expansion
    diff_g = np.where(
        (r > 1e6) & (y < 1e4),
        y * log_r + y * (y - 1.0) / (2.0 * r) - y * (y - 1.0) * (2.0 * y - 1.0) / (12.0 * r * r),
        gammaln(y + r) - gammaln(r),
    )
    return diff_g - gammaln(y + 1.0) + term_r + term_y


def count_loglik_vec(y, z, ln_x0, params, mean_spec, family, extra=None, offset=None, zi_deg=1):
    """Return per-observation log-likelihood vector."""
    km = mean_nparams(mean_spec, extra)
    log_mu = eval_log_mean(params[:km], z, ln_x0, mean_spec, extra)
    if offset is not None:
        log_mu = log_mu + offset
    log_mu = np.clip(log_mu, -30.0, 25.0)
    rest = params[km:]

    if family == "poisson":
        return logpmf_poisson(y, log_mu)
    elif family == "nb2":
        # alpha = exp(rest[0]) => log_r = -rest[0]
        return logpmf_nb_logr(y, log_mu, -rest[0])
    elif family == "nb1":
        # Var = mu + phi*mu => r = mu/phi => log_r = log_mu - rest[0]
        return logpmf_nb_logr(y, log_mu, log_mu - rest[0])
    elif family == "nbp":
        # Var = mu + gamma * mu^delta => r = mu^(2-delta)/gamma
        log_gamma, delta = rest[0], rest[1]
        log_r = (2.0 - delta) * log_mu - log_gamma
        return logpmf_nb_logr(y, log_mu, log_r)
    elif family == "nb2_het":
        # log_alpha(z) = g0 + g1*z
        log_alpha = np.clip(rest[0] + rest[1] * z, -18.0, 10.0)
        return logpmf_nb_logr(y, log_mu, -log_alpha)
    elif family == "nb2_het2":
        log_alpha = np.clip(rest[0] + rest[1] * z + rest[2] * z * z, -18.0, 10.0)
        return logpmf_nb_logr(y, log_mu, -log_alpha)
    elif family == "zip":
        # logit(pi) = eta0 (+ eta1*z)
        if zi_deg == 0:
            logit_pi = rest[0]
        elif zi_deg == 1:
            logit_pi = rest[0] + rest[1] * z
        else:
            logit_pi = rest[0] + rest[1] * z + rest[2] * z * z
        logit_pi = np.clip(logit_pi, -20.0, 20.0)
        log_pi = -np.logaddexp(0.0, -logit_pi)
        log_1mpi = -np.logaddexp(0.0, logit_pi)
        lp = logpmf_poisson(y, log_mu)
        return np.where(y == 0, np.logaddexp(log_pi, log_1mpi + lp), log_1mpi + lp)
    elif family in ("zinb2", "zinb2_het"):
        if family == "zinb2":
            log_alpha = np.full_like(z, np.clip(rest[0], -18.0, 10.0))
            eta = rest[1:]
        else:
            log_alpha = np.clip(rest[0] + rest[1] * z, -18.0, 10.0)
            eta = rest[2:]
        if zi_deg == 0:
            logit_pi = np.full_like(z, eta[0])
        elif zi_deg == 1:
            logit_pi = eta[0] + eta[1] * z
        else:
            logit_pi = eta[0] + eta[1] * z + eta[2] * z * z
        logit_pi = np.clip(logit_pi, -20.0, 20.0)
        log_pi = -np.logaddexp(0.0, -logit_pi)
        log_1mpi = -np.logaddexp(0.0, logit_pi)
        lp = logpmf_nb_logr(y, log_mu, -log_alpha)
        return np.where(y == 0, np.logaddexp(log_pi, log_1mpi + lp), log_1mpi + lp)
    elif family in ("hnb2", "hnb2_het"):
        # logit P(Y > 0) = eta0 + eta1*z (+ eta2*z^2)
        if family == "hnb2":
            log_alpha = np.full_like(z, np.clip(rest[0], -18.0, 10.0))
            eta = rest[1:]
        else:
            log_alpha = np.clip(rest[0] + rest[1] * z, -18.0, 10.0)
            eta = rest[2:]
        if zi_deg == 1:
            logit_p = eta[0] + eta[1] * z
        else:
            logit_p = eta[0] + eta[1] * z + eta[2] * z * z
        logit_p = np.clip(logit_p, -20.0, 20.0)
        log_p = -np.logaddexp(0.0, -logit_p)
        log_1mp = -np.logaddexp(0.0, logit_p)
        lp = logpmf_nb_logr(y, log_mu, -log_alpha)
        lp0 = logpmf_nb_logr(np.zeros_like(y), log_mu, -log_alpha)
        return np.where(y == 0, log_1mp, log_p + lp - log1mexp(lp0))
    else:
        raise ValueError(f"Unknown count family: {family}")


def marginal_log_mean_count(z, ln_x0, params, mean_spec, family, extra=None, offset=None, zi_deg=1):
    """Exact log E[Y | x] marginalizing over zero-inflation or hurdle."""
    km = mean_nparams(mean_spec, extra)
    log_mu = eval_log_mean(params[:km], z, ln_x0, mean_spec, extra)
    if offset is not None:
        log_mu = log_mu + offset
    log_mu = np.clip(log_mu, -30.0, 25.0)
    rest = params[km:]
    if family in ("poisson", "nb2", "nb1", "nbp", "nb2_het", "nb2_het2"):
        return log_mu
    elif family == "zip":
        eta = rest
        logit_pi = eta[0] if zi_deg == 0 else (eta[0] + eta[1] * z if zi_deg == 1 else eta[0] + eta[1] * z + eta[2] * z * z)
        log_1mpi = -np.logaddexp(0.0, np.clip(logit_pi, -20.0, 20.0))
        return log_1mpi + log_mu
    elif family in ("zinb2", "zinb2_het"):
        eta = rest[1:] if family == "zinb2" else rest[2:]
        logit_pi = eta[0] if zi_deg == 0 else (eta[0] + eta[1] * z if zi_deg == 1 else eta[0] + eta[1] * z + eta[2] * z * z)
        log_1mpi = -np.logaddexp(0.0, np.clip(logit_pi, -20.0, 20.0))
        return log_1mpi + log_mu
    elif family in ("hnb2", "hnb2_het"):
        if family == "hnb2":
            log_alpha = np.full_like(z, np.clip(rest[0], -18.0, 10.0))
            eta = rest[1:]
        else:
            log_alpha = np.clip(rest[0] + rest[1] * z, -18.0, 10.0)
            eta = rest[2:]
        logit_p = eta[0] + eta[1] * z if zi_deg == 1 else eta[0] + eta[1] * z + eta[2] * z * z
        log_p = -np.logaddexp(0.0, -np.clip(logit_p, -20.0, 20.0))
        lp0 = logpmf_nb_logr(np.zeros_like(z), log_mu, -log_alpha)
        return log_p + log_mu - log1mexp(lp0)
    raise ValueError(family)


def family_nparams(family, zi_deg=1):
    if family == "poisson":
        return 0
    if family in ("nb2", "nb1"):
        return 1
    if family in ("nbp", "nb2_het"):
        return 2
    if family == "nb2_het2":
        return 3
    if family == "zip":
        return zi_deg + 1
    if family == "zinb2":
        return 1 + (zi_deg + 1)
    if family == "zinb2_het":
        return 2 + (zi_deg + 1)
    if family == "hnb2":
        return 1 + (zi_deg + 1)
    if family == "hnb2_het":
        return 2 + (zi_deg + 1)
    raise ValueError(family)


def family_init_bounds(family, zi_deg=1):
    if family == "poisson":
        return np.array([]), []
    elif family in ("nb2", "nb1"):
        return np.array([-0.5]), [(-14.0, 8.0)]
    elif family == "nbp":
        return np.array([-0.5, 1.8]), [(-14.0, 8.0), (0.0, 3.5)]
    elif family == "nb2_het":
        return np.array([-0.5, 0.0]), [(-14.0, 8.0), (-5.0, 5.0)]
    elif family == "nb2_het2":
        return np.array([-0.5, 0.0, 0.0]), [(-14.0, 8.0), (-5.0, 5.0), (-3.0, 3.0)]
    elif family == "zip":
        p = [-2.0] + [0.0] * zi_deg
        b = [(-15.0, 10.0)] + [(-6.0, 6.0)] * zi_deg
        return np.array(p), b
    elif family == "zinb2":
        p = [-0.5, -2.5] + [0.0] * zi_deg
        b = [(-14.0, 8.0), (-15.0, 10.0)] + [(-6.0, 6.0)] * zi_deg
        return np.array(p), b
    elif family == "zinb2_het":
        p = [-0.5, 0.0, -2.5] + [0.0] * zi_deg
        b = [(-14.0, 8.0), (-5.0, 5.0), (-15.0, 10.0)] + [(-6.0, 6.0)] * zi_deg
        return np.array(p), b
    elif family == "hnb2":
        p = [-0.5, -0.5, 1.2] + [0.0] * max(zi_deg - 1, 0)
        b = [(-14.0, 8.0), (-15.0, 15.0), (-8.0, 8.0)] + [(-5.0, 5.0)] * max(zi_deg - 1, 0)
        return np.array(p), b
    elif family == "hnb2_het":
        p = [-0.5, 0.0, -0.5, 1.2] + [0.0] * max(zi_deg - 1, 0)
        b = [(-14.0, 8.0), (-5.0, 5.0), (-15.0, 15.0), (-8.0, 8.0)] + [(-5.0, 5.0)] * max(zi_deg - 1, 0)
        return np.array(p), b
    raise ValueError(family)


def _mean_bounds(spec, z, km):
    zmin, zmax = float(z.min()), float(z.max())
    if spec == "piecewise":
        return [(-25.0, 25.0), (-10.0, 10.0), (-10.0, 10.0), (zmin + 0.1, zmax - 0.1)]
    elif spec == "threshold_hard":
        return [(-25.0, 25.0), (zmin - 2.0, zmax - 0.1)]
    elif spec == "rate_logistic":
        return [(-25.0, 25.0), (-25.0, 25.0), (zmin - 2.0, zmax + 2.0), (-2.5, 2.5)]
    elif spec == "shifted_power":
        return [(-25.0, 25.0), (-25.0, 25.0), (-5.0, 5.0)]
    elif spec == "affine_pos":
        return [(-25.0, 25.0), (-25.0, 25.0)]
    else:
        return [(-25.0, 25.0)] * km


def fit_count_model(
    y, x, mean_spec="power", family="nb2", x0=None, offset=None, zi_deg=1,
    n_starts=6, seed=0, gtol=1e-8, ftol=1e-12, extra=None, init_params=None,
    profile_zc_grid=25, pw_tau=0.0,
):
    """Fit a count scaling model by multi-start L-BFGS-B MLE."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    ln_x0 = float(np.log(x0))
    z = np.log(x / x0)
    extra = dict(extra) if extra is not None else {}

    if mean_spec.startswith("spline_") and "B" not in extra:
        K = mean_nparams(mean_spec)
        B, knots = make_natural_spline_basis(z, K=K)
        extra["B"] = B
        extra["knots"] = knots
    if mean_spec == "piecewise":
        extra["tau"] = pw_tau

    km = mean_nparams(mean_spec, extra)
    m_bounds = _mean_bounds(mean_spec, z, km)
    f_init, f_bounds = family_init_bounds(family, zi_deg)
    bounds = m_bounds + f_bounds
    k = len(bounds)

    def nll(p):
        ll = count_loglik_vec(y, z, ln_x0, p, mean_spec, family, extra, offset, zi_deg)
        val = -float(np.sum(ll))
        return val if np.isfinite(val) else 1e30

    rng = np.random.default_rng(seed)

    # Special global profile scan for piecewise breakpoint (critical to avoid local minima)
    if mean_spec == "piecewise" and init_params is None:
        z_grid = np.quantile(z, np.linspace(0.05, 0.95, profile_zc_grid))
        best_res = None
        # Warm start from power fit
        p_pow = fit_count_model(y, x, "power", family, x0=x0, offset=offset, zi_deg=zi_deg,
                                n_starts=3, seed=seed, gtol=1e-7)
        c_p, b_p = p_pow["params"][0], p_pow["params"][1]
        f_p = p_pow["params"][2:]
        for zc in z_grid:
            p0 = np.concatenate([[c_p, b_p, 0.0, zc], f_p])
            # Fix zc during scan for smooth fast convex-ish optimization
            def nll_fix(q):
                pp = np.empty(k)
                pp[:3] = q[:3]
                pp[3] = zc
                pp[4:] = q[3:]
                return nll(pp)
            q0 = np.concatenate([p0[:3], p0[4:]])
            qb = bounds[:3] + bounds[4:]
            r = minimize(nll_fix, q0, method="L-BFGS-B", bounds=qb, options={"ftol": 1e-10, "gtol": 1e-6})
            if best_res is None or r.fun < best_res.fun:
                best_res = (r.fun, np.concatenate([r.x[:3], [zc], r.x[3:]]))
                best_fun = r.fun
                best_p_scan = np.concatenate([r.x[:3], [zc], r.x[3:]])
                best_res = type("R", (), {"fun": best_fun, "x": best_p_scan})()
        # Refine jointly freeing zc from top scan optimum plus slight perturbations
        starts = [best_res.x]
        for dz in (-0.3, -0.1, 0.1, 0.3):
            ps = best_res.x.copy()
            ps[3] = np.clip(ps[3] + dz, bounds[3][0] + 1e-3, bounds[3][1] - 1e-3)
            starts.append(ps)
    else:
        starts = []
        if init_params is not None:
            starts.append(np.asarray(init_params, dtype=float))
        base_m = default_mean_init(y, z, mean_spec, extra)
        base_p = np.concatenate([base_m, f_init])
        starts.append(base_p)
        if mean_spec == "rate_logistic":
            # Add diverse initializations covering low/high breakpoints and widths
            r_avg = np.log(max(y.sum() / np.exp(z).sum(), 1e-10))
            for zc0 in (-1.0, 0.0, 1.0, 2.0):
                for lw in (np.log(0.4), np.log(1.0)):
                    ps = np.concatenate([[r_avg - 0.8, r_avg + 0.6, zc0, lw], f_init])
                    starts.append(ps)
        while len(starts) < n_starts:
            ps = base_p.copy()
            for j in range(k):
                lo, hi = bounds[j]
                scale = 0.5 if j < km else 0.7
                ps[j] = np.clip(ps[j] + rng.normal(0.0, scale), lo + 1e-3, hi - 1e-3)
            starts.append(ps)

    best = None
    for s_idx, p0 in enumerate(starts):
        p0c = np.array([np.clip(p0[j], bounds[j][0] + 1e-6, bounds[j][1] - 1e-6) for j in range(k)])
        res = minimize(
            nll, p0c, method="L-BFGS-B", bounds=bounds,
            options={"ftol": ftol, "gtol": gtol, "maxiter": 2000},
        )
        if best is None or res.fun < best.fun:
            best = res

    ll_vec = count_loglik_vec(y, z, ln_x0, best.x, mean_spec, family, extra, offset, zi_deg)
    ll = float(np.sum(ll_vec))
    aic = 2 * k - 2 * ll
    bic = k * np.log(n) - 2 * ll

    # Numerical Hessian for SEs
    se, cov, max_grad = numerical_se(nll, best.x, bounds)

    return {
        "mean_spec": mean_spec,
        "family": family,
        "zi_deg": zi_deg,
        "n": n,
        "k": k,
        "x0": x0,
        "params": best.x,
        "se": se,
        "cov": cov,
        "loglik": ll,
        "ll_vec": ll_vec,
        "aic": aic,
        "bic": bic,
        "success": bool(best.success),
        "nit": int(best.nit),
        "max_grad": float(max_grad),
        "extra": extra,
        "message": str(best.message),
    }


def numerical_se(nll, p, bounds=None, eps=1e-4):
    """Central-difference Hessian standard errors (handles boundary params safely)."""
    k = len(p)
    grad = np.zeros(k)
    H = np.zeros((k, k))
    f0 = nll(p)
    steps = np.maximum(eps * np.maximum(1.0, np.abs(p)), 1e-5)
    # Clip steps away from active bounds
    if bounds is not None:
        for i in range(k):
            lo, hi = bounds[i]
            steps[i] = min(steps[i], 0.25 * max(p[i] - lo, 1e-7), 0.25 * max(hi - p[i], 1e-7))
    active = np.ones(k, dtype=bool)
    if bounds is not None:
        for i in range(k):
            lo, hi = bounds[i]
            if (p[i] - lo < 1e-5) or (hi - p[i] < 1e-5):
                active[i] = False
    for i in range(k):
        ei = np.zeros(k)
        ei[i] = steps[i]
        fp = nll(p + ei)
        fm = nll(p - ei)
        grad[i] = (fp - fm) / (2.0 * steps[i])
        H[i, i] = (fp - 2.0 * f0 + fm) / (steps[i] ** 2)
    for i in range(k):
        for j in range(i + 1, k):
            ei = np.zeros(k); ei[i] = steps[i]
            ej = np.zeros(k); ej[j] = steps[j]
            fpp = nll(p + ei + ej)
            fpm = nll(p + ei - ej)
            fmp = nll(p - ei + ej)
            fmm = nll(p - ei - ej)
            val = (fpp - fpm - fmp + fmm) / (4.0 * steps[i] * steps[j])
            H[i, j] = H[j, i] = val
    se = np.full(k, np.nan)
    cov = np.full((k, k), np.nan)
    idx = np.where(active)[0]
    if len(idx) > 0:
        Hsub = H[np.ix_(idx, idx)]
        try:
            csub = np.linalg.inv(Hsub)
            diag = np.diag(csub)
            cov[np.ix_(idx, idx)] = csub
            for m, ii in enumerate(idx):
                if diag[m] > 0:
                    se[ii] = np.sqrt(diag[m])
        except np.linalg.LinAlgError:
            try:
                csub = np.linalg.pinv(Hsub)
                diag = np.diag(csub)
                cov[np.ix_(idx, idx)] = csub
                for m, ii in enumerate(idx):
                    if diag[m] > 0:
                        se[ii] = np.sqrt(diag[m])
            except Exception:
                pass
    max_g = float(np.max(np.abs(grad[active]))) if active.any() else 0.0
    return se, cov, max_g


def local_slope_curve(fit, x_grid, offset=None, h=1e-4):
    """Compute exact marginal local slope beta(x) = d log E[Y|x] / d log x."""
    x_grid = np.asarray(x_grid, dtype=float)
    z = np.log(x_grid / fit["x0"])
    ln_x0 = np.log(fit["x0"])
    extra_p = dict(fit["extra"])
    extra_m = dict(fit["extra"])
    if fit["mean_spec"].startswith("spline_"):
        extra_p["B"], _ = make_natural_spline_basis(z + h, knots=fit["extra"]["knots"])
        extra_m["B"], _ = make_natural_spline_basis(z - h, knots=fit["extra"]["knots"])
        extra_0 = {"B": make_natural_spline_basis(z, knots=fit["extra"]["knots"])[0], "knots": fit["extra"]["knots"]}
    else:
        extra_0 = fit["extra"]
    lp = marginal_log_mean_count(z + h, ln_x0, fit["params"], fit["mean_spec"], fit["family"], extra_p, offset, fit["zi_deg"])
    lm = marginal_log_mean_count(z - h, ln_x0, fit["params"], fit["mean_spec"], fit["family"], extra_m, offset, fit["zi_deg"])
    l0 = marginal_log_mean_count(z, ln_x0, fit["params"], fit["mean_spec"], fit["family"], extra_0, offset, fit["zi_deg"])
    return (lp - lm) / (2.0 * h), np.exp(l0)


def vuong_test(fit1, fit2, bic_corr=True):
    """Vuong closeness test (positive z favors fit1 over fit2)."""
    d = fit1["ll_vec"] - fit2["ll_vec"]
    n = len(d)
    if bic_corr:
        corr = 0.5 * (fit1["k"] - fit2["k"]) * np.log(n) / n
    else:
        corr = (fit1["k"] - fit2["k"]) / n
    d_adj = d - corr
    sd = np.std(d, ddof=1)
    if sd <= 1e-12:
        return 0.0, 1.0
    z = np.sqrt(n) * np.mean(d_adj) / sd
    p = 2.0 * norm.sf(abs(z))
    return float(z), float(p)


def dunn_smyth_residuals_count(y, x, fit, seed=42):
    """Randomized quantile residuals (Dunn & Smyth 1996) for discrete counts.

    Well-specified models produce i.i.d. N(0, 1) residuals regardless of zeros.
    """
    rng = np.random.default_rng(seed)
    y = np.asarray(y, dtype=float)
    z = np.log(x / fit["x0"])
    ln_x0 = np.log(fit["x0"])
    km = mean_nparams(fit["mean_spec"], fit["extra"])
    log_mu = np.clip(eval_log_mean(fit["params"][:km], z, ln_x0, fit["mean_spec"], fit["extra"]), -30.0, 25.0)
    rest = fit["params"][km:]
    fam = fit["family"]
    zi_deg = fit["zi_deg"]

    # Compute exact CDF F(y) and F(y-1) using vectorized pmf accumulation up to y_max? No, use scipy.stats.nbinom/poisson!
    from scipy.stats import poisson as sp_pois, nbinom as sp_nbinom
    mu = np.exp(log_mu)
    if fam == "poisson":
        F_hi = sp_pois.cdf(y, mu)
        F_lo = np.where(y > 0, sp_pois.cdf(y - 1, mu), 0.0)
    else:
        if fam == "nb2":
            r = np.exp(-np.clip(rest[0], -18.0, 10.0)) * np.ones_like(mu)
        elif fam == "nb1":
            r = mu / np.exp(np.clip(rest[0], -18.0, 10.0))
        elif fam == "nbp":
            r = np.exp((2.0 - rest[1]) * log_mu - rest[0])
        elif fam in ("nb2_het", "nb2_het2"):
            la = rest[0] + rest[1] * z if fam == "nb2_het" else rest[0] + rest[1] * z + rest[2] * z * z
            r = np.exp(-np.clip(la, -18.0, 10.0))
        elif fam in ("zinb2", "zinb2_het", "hnb2", "hnb2_het"):
            if fam in ("zinb2", "hnb2"):
                r = np.exp(-np.clip(rest[0], -18.0, 10.0)) * np.ones_like(mu)
                eta = rest[1:]
            else:
                r = np.exp(-np.clip(rest[0] + rest[1] * z, -18.0, 10.0))
                eta = rest[2:]
        else:
            raise ValueError(fam)
        p_nb = r / (r + mu)
        p_nb = np.clip(p_nb, 1e-15, 1.0 - 1e-15)
        F_nb_hi = sp_nbinom.cdf(y, r, p_nb)
        F_nb_lo = np.where(y > 0, sp_nbinom.cdf(y - 1, r, p_nb), 0.0)
        if fam in ("nb2", "nb1", "nbp", "nb2_het", "nb2_het2"):
            F_hi, F_lo = F_nb_hi, F_nb_lo
        elif fam in ("zinb2", "zinb2_het"):
            logit_pi = eta[0] if zi_deg == 0 else (eta[0] + eta[1] * z if zi_deg == 1 else eta[0] + eta[1] * z + eta[2] * z * z)
            pi = expit(np.clip(logit_pi, -20.0, 20.0))
            F_hi = pi + (1.0 - pi) * F_nb_hi
            F_lo = np.where(y > 0, pi + (1.0 - pi) * F_nb_lo, 0.0)
        else:  # hurdle
            logit_p = eta[0] + eta[1] * z if zi_deg == 1 else eta[0] + eta[1] * z + eta[2] * z * z
            p_pos = expit(np.clip(logit_p, -20.0, 20.0))
            p0_nb = sp_nbinom.pmf(0, r, p_nb)
            denom = np.maximum(1.0 - p0_nb, 1e-15)
            F_hi = np.where(y == 0, 1.0 - p_pos, (1.0 - p_pos) + p_pos * np.maximum(F_nb_hi - p0_nb, 0.0) / denom)
            F_lo = np.where(y == 0, 0.0, np.where(y == 1, 1.0 - p_pos, (1.0 - p_pos) + p_pos * np.maximum(F_nb_lo - p0_nb, 0.0) / denom))

    u = rng.uniform(np.clip(F_lo, 0.0, 1.0), np.clip(F_hi, 0.0, 1.0))
    u = np.clip(u, 1e-12, 1.0 - 1e-12)
    r_q = norm.ppf(u)
    ks_stat, ks_p = kstest(r_q, "norm")
    return r_q, float(ks_stat), float(ks_p)


# ---------------------------------------------------------------------------
# Continuous positive models (for GDP, road miles)
# ---------------------------------------------------------------------------
def cont_loglik_vec(y, z, ln_x0, params, mean_spec, family, extra=None):
    km = mean_nparams(mean_spec, extra)
    log_m = np.clip(eval_log_mean(params[:km], z, ln_x0, mean_spec, extra), -30.0, 30.0)
    rest = params[km:]
    if family == "lognormal_het":
        # Exact Leitao et al. 2016: V = gamma * m^delta
        log_gamma, delta = rest[0], rest[1]
        log_ratio = np.clip(log_gamma + (delta - 2.0) * log_m, -20.0, 15.0)
        sig2 = np.log1p(np.exp(log_ratio))
        sig = np.sqrt(sig2)
        mu_ln = log_m - 0.5 * sig2
        ly = np.log(y)
        return -0.5 * ((ly - mu_ln) / sig) ** 2 - np.log(sig * np.sqrt(2.0 * np.pi)) - ly
    elif family == "lognormal_z":
        # Homoscedastic or z-dependent log-variance sigma^2(z) = exp(g0 + g1*z)
        log_sig2 = np.clip(rest[0] + rest[1] * z, -12.0, 6.0)
        sig2 = np.exp(log_sig2)
        sig = np.sqrt(sig2)
        mu_ln = log_m - 0.5 * sig2
        ly = np.log(y)
        return -0.5 * ((ly - mu_ln) / sig) ** 2 - np.log(sig * np.sqrt(2.0 * np.pi)) - ly
    elif family == "gamma_het":
        # V = phi(z) * m^2, log phi(z) = g0 + g1*z; shape k = 1/phi
        log_phi = np.clip(rest[0] + rest[1] * z, -12.0, 6.0)
        k_s = np.exp(-log_phi)
        # Gamma(k, scale=m/k): k*log(k) - k*log(m) + (k-1)*log(y) - k*y/m - gammaln(k)
        return k_s * (-log_phi - log_m) + (k_s - 1.0) * np.log(y) - k_s * (y * np.exp(-log_m)) - gammaln(k_s)
    raise ValueError(family)


def fit_cont_model(y, x, mean_spec="power", family="lognormal_het", x0=None, n_starts=6, seed=0, extra=None, profile_zc_grid=25):
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    ln_x0 = float(np.log(x0))
    z = np.log(x / x0)
    extra = dict(extra) if extra is not None else {}
    if mean_spec.startswith("spline_") and "B" not in extra:
        K = mean_nparams(mean_spec)
        B, knots = make_natural_spline_basis(z, K=K)
        extra["B"] = B
        extra["knots"] = knots
    km = mean_nparams(mean_spec, extra)
    m_bounds = _mean_bounds(mean_spec, z, km)
    if family == "lognormal_het":
        f_init, f_bounds = np.array([-1.0, 1.9]), [(-14.0, 10.0), (0.0, 3.0)]
    elif family in ("lognormal_z", "gamma_het"):
        f_init, f_bounds = np.array([-1.5, 0.0]), [(-12.0, 6.0), (-4.0, 4.0)]
    else:
        raise ValueError(family)
    bounds = m_bounds + f_bounds
    k = len(bounds)

    def nll(p):
        val = -float(np.sum(cont_loglik_vec(y, z, ln_x0, p, mean_spec, family, extra)))
        return val if np.isfinite(val) else 1e30

    # OLS warm start for power
    b_ols, c_ols = np.polyfit(z, np.log(y), 1)
    rng = np.random.default_rng(seed)

    if mean_spec == "piecewise":
        z_grid = np.quantile(z, np.linspace(0.05, 0.95, profile_zc_grid))
        best_scan = None
        for zc in z_grid:
            def nll_fix(q):
                pp = np.empty(k); pp[:3] = q[:3]; pp[3] = zc; pp[4:] = q[3:]
                return nll(pp)
            q0 = np.concatenate([[c_ols, b_ols, 0.0], f_init])
            qb = bounds[:3] + bounds[4:]
            r = minimize(nll_fix, q0, method="L-BFGS-B", bounds=qb, options={"ftol": 1e-10, "gtol": 1e-6})
            if best_scan is None or r.fun < best_scan[0]:
                best_scan = (r.fun, np.concatenate([r.x[:3], [zc], r.x[3:]]))
        starts = [best_scan[1]]
        for dz in (-0.3, 0.3):
            ps = best_scan[1].copy()
            ps[3] = np.clip(ps[3] + dz, bounds[3][0] + 1e-3, bounds[3][1] - 1e-3)
            starts.append(ps)
    else:
        base_m = default_mean_init(y, z, mean_spec, extra)
        if mean_spec in ("power", "quadratic", "cubic"):
            base_m[0], base_m[1] = c_ols, b_ols
        base_p = np.concatenate([base_m, f_init])
        starts = [base_p]
        while len(starts) < n_starts:
            ps = base_p.copy()
            for j in range(k):
                lo, hi = bounds[j]
                ps[j] = np.clip(ps[j] + rng.normal(0.0, 0.4), lo + 1e-3, hi - 1e-3)
            starts.append(ps)

    best = None
    for p0 in starts:
        p0c = np.array([np.clip(p0[j], bounds[j][0] + 1e-6, bounds[j][1] - 1e-6) for j in range(k)])
        r = minimize(nll, p0c, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 2000})
        if best is None or r.fun < best.fun:
            best = r
    ll_vec = cont_loglik_vec(y, z, ln_x0, best.x, mean_spec, family, extra)
    ll = float(np.sum(ll_vec))
    se, cov, max_grad = numerical_se(nll, best.x, bounds)
    return {
        "mean_spec": mean_spec, "family": family, "zi_deg": 0, "n": n, "k": k, "x0": x0,
        "params": best.x, "se": se, "cov": cov, "loglik": ll, "ll_vec": ll_vec,
        "aic": 2 * k - 2 * ll, "bic": k * np.log(n) - 2 * ll,
        "success": bool(best.success), "max_grad": float(max_grad), "extra": extra,
    }


# ---------------------------------------------------------------------------
# Spatial graphs, Moran's I, Leroux-CAR GLMM (sparse Laplace), Low-rank GP
# ---------------------------------------------------------------------------
def haversine_km(lat1, lon1, lat2, lon2):
    R = 6371.0088
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp = p2 - p1
    dl = np.radians(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * R * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def latlon_to_xyz(lat, lon):
    R = 6371.0088
    la, lo = np.radians(lat), np.radians(lon)
    return np.column_stack([R * np.cos(la) * np.cos(lo), R * np.cos(la) * np.sin(lo), R * np.sin(la)])


def build_delaunay_adj(lat, lon):
    """Symmetric binary adjacency from planar Delaunay triangulation (projected lon*cos(lat0), lat)."""
    lat0 = np.mean(lat)
    pts = np.column_stack([lon * np.cos(np.radians(lat0)), lat])
    # Tiny jitter only if exact duplicate coords exist
    if len(np.unique(pts, axis=0)) < len(pts):
        rng = np.random.default_rng(0)
        pts = pts + rng.normal(0.0, 1e-6, pts.shape)
    tri = Delaunay(pts)
    n = len(pts)
    edges = set()
    for s in tri.simplices:
        for a, b in ((s[0], s[1]), (s[1], s[2]), (s[0], s[2])):
            if a > b:
                a, b = b, a
            edges.add((int(a), int(b)))
    rows = np.array([e[0] for e in edges] + [e[1] for e in edges], dtype=int)
    cols = np.array([e[1] for e in edges] + [e[0] for e in edges], dtype=int)
    A = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return A


def build_knn_adj(lat, lon, k=10):
    """Symmetric binary adjacency from chord-distance k-nearest neighbors (exact spherical order)."""
    from scipy.spatial import cKDTree
    xyz = latlon_to_xyz(lat, lon)
    n = len(xyz)
    tree = cKDTree(xyz)
    _, idxs = tree.query(xyz, k=k + 1)
    rows, cols = [], []
    for i in range(n):
        for j in idxs[i, 1:]:
            rows.append(i); cols.append(int(j))
            rows.append(int(j)); cols.append(i)
    A = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    A.data[:] = 1.0
    A.eliminate_zeros()
    return A


def morans_i(resid, A, n_perm=199, seed=0):
    """Global Moran's I with analytical z-score under randomization + permutation p-value."""
    r = np.asarray(resid, dtype=float)
    r = r - np.mean(r)
    n = len(r)
    W = A.astype(float)
    S0 = float(W.sum())
    num = float(r @ (W @ r))
    den = float(r @ r)
    if den <= 1e-18 or S0 <= 0:
        return {"I": 0.0, "E_I": 0.0, "z": 0.0, "p_norm": 1.0, "p_perm": 1.0}
    I = (n / S0) * (num / den)
    E_I = -1.0 / (n - 1.0)
    # Randomization variance (Cliff & Ord)
    W_sym = 0.5 * (W + W.T)
    S1 = 0.5 * float((2.0 * W_sym).power(2).sum())
    row_sum = np.asarray(W.sum(axis=1)).ravel()
    col_sum = np.asarray(W.sum(axis=0)).ravel()
    S2 = float(np.sum((row_sum + col_sum) ** 2))
    m2 = den / n
    m4 = float(np.mean(r ** 4))
    b2 = m4 / (m2 ** 2)
    A_t = n * ((n * n - 3 * n + 3) * S1 - n * S2 + 3 * S0 * S0)
    B_t = b2 * ((n * n - n) * S1 - 2 * n * S2 + 6 * S0 * S0)
    C_t = (n - 1) * (n - 2) * (n - 3) * S0 * S0
    var_I = (A_t - B_t) / C_t - E_I ** 2
    z = (I - E_I) / np.sqrt(max(var_I, 1e-18))
    p_norm = 2.0 * norm.sf(abs(z))
    if n_perm > 0:
        rng = np.random.default_rng(seed)
        ge = 0
        for _ in range(n_perm):
            rp = rng.permutation(r)
            Ip = (n / S0) * (float(rp @ (W @ rp)) / den)
            if abs(Ip - E_I) >= abs(I - E_I):
                ge += 1
        p_perm = (ge + 1.0) / (n_perm + 1.0)
    else:
        p_perm = float("nan")
    return {"I": float(I), "E_I": float(E_I), "z": float(z), "p_norm": float(p_norm), "p_perm": float(p_perm)}


def fit_uf_fe_nb2(y, x, groups, mean_spec="power", het=True, x0=None, extra=None, profile_zc_grid=11):
    """Fit NB2 / NB2-het with categorical fixed effects (e.g., 27 Brazilian UFs)."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    ln_x0 = float(np.log(x0))
    z = np.log(x / x0)
    extra = dict(extra) if extra is not None else {}
    if mean_spec.startswith("spline_") and "B" not in extra:
        B, knots = make_natural_spline_basis(z, K=mean_nparams(mean_spec))
        extra["B"] = B; extra["knots"] = knots
    uniq = np.unique(groups)
    G = len(uniq)
    gmap = {g: i for i, g in enumerate(uniq)}
    gidx = np.array([gmap[g] for g in groups], dtype=int)
    # Sum-to-zero / drop first group indicator (G-1 free params)
    # Mean: c + f(z) + delta_{g}, with delta_0 = 0
    km = mean_nparams(mean_spec, extra)
    kd = 2 if het else 1
    k_fe = G - 1
    k = km + kd + k_fe

    def nll_grad_off(p):
        pm = p[:km]
        pd_ = p[km:km + kd]
        pf = np.concatenate([[0.0], p[km + kd:]])
        log_mu = np.clip(eval_log_mean(pm, z, ln_x0, mean_spec, extra) + pf[gidx], -30.0, 25.0)
        log_alpha = np.clip(pd_[0] + (pd_[1] * z if het else 0.0), -18.0, 10.0)
        ll = np.sum(logpmf_nb_logr(y, log_mu, -log_alpha))
        return -float(ll) if np.isfinite(ll) else 1e30

    # Warm start from non-spatial fit
    fam = "nb2_het" if het else "nb2"
    base = fit_count_model(y, x, mean_spec=mean_spec, family=fam, x0=x0, extra=extra, profile_zc_grid=profile_zc_grid)
    p0 = np.concatenate([base["params"], np.zeros(k_fe)])
    bounds = _mean_bounds(mean_spec, z, km) + ([(-14.0, 8.0), (-5.0, 5.0)] if het else [(-14.0, 8.0)]) + [(-8.0, 8.0)] * k_fe
    p0 = np.array([np.clip(p0[j], bounds[j][0] + 1e-5, bounds[j][1] - 1e-5) for j in range(k)])

    # For piecewise, re-scan zc with fixed effects!
    if mean_spec == "piecewise":
        z_grid = np.quantile(z, np.linspace(0.08, 0.92, 17))
        best_sc = None
        for zc in z_grid:
            def nll_fix(q):
                pp = np.empty(k); pp[:3] = q[:3]; pp[3] = zc; pp[4:] = q[3:]
                return nll_grad_off(pp)
            q0 = np.concatenate([p0[:3], p0[4:]])
            qb = bounds[:3] + bounds[4:]
            r = minimize(nll_fix, q0, method="L-BFGS-B", bounds=qb, options={"ftol": 1e-10, "gtol": 1e-5})
            if best_sc is None or r.fun < best_sc[0]:
                best_sc = (r.fun, np.concatenate([r.x[:3], [zc], r.x[3:]]))
        p0 = best_sc[1]

    res = minimize(nll_grad_off, p0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-12, "gtol": 1e-7, "maxiter": 2000})
    ll = -float(res.fun)
    # Extract fitted log_mu and per-obs loglik
    pm = res.x[:km]; pd_ = res.x[km:km + kd]; pf = np.concatenate([[0.0], res.x[km + kd:]])
    log_mu = np.clip(eval_log_mean(pm, z, ln_x0, mean_spec, extra) + pf[gidx], -30.0, 25.0)
    log_alpha = np.clip(pd_[0] + (pd_[1] * z if het else 0.0), -18.0, 10.0)
    ll_vec = logpmf_nb_logr(y, log_mu, -log_alpha)
    # SEs for fixed-effect scaling params only (conditional on FE via full Hessian)
    se, cov, max_grad = numerical_se(nll_grad_off, res.x, bounds)
    return {
        "mean_spec": mean_spec, "family": fam + "_uf_fe", "n": n, "k": k, "x0": x0,
        "params": res.x, "se": se, "cov": cov, "loglik": ll, "ll_vec": ll_vec,
        "aic": 2 * k - 2 * ll, "bic": k * np.log(n) - 2 * ll,
        "success": bool(res.success), "max_grad": float(max_grad), "extra": extra,
        "groups": uniq, "log_mu": log_mu, "log_alpha": log_alpha,
        "fe_effects": pf,
    }


def fit_leroux_car_nb2_laplace(
    y, x, lat, lon, A, mean_spec="power", het=True, x0=None, extra=None,
    rho_init=0.95, log_tau_init=0.5, zc_fixed=None, var_correct=False,
    max_outer=60, tol_u=1e-7, eps_opt=5e-4, gtol_opt=2e-3, ftol_opt=1e-7,
    compute_se=True, init_params=None,
):
    """Exact sparse Laplace-approximated Leroux-CAR NB2 / NB2-het GLMM.

    Model:
        Y_i | u_i ~ NB2(exp(log m0(x_i) + u_i), alpha(x_i))
        u ~ N(0, tau^-1 Q(rho)^-1),  Q(rho) = (1 - rho) I + rho (D - A)
    Exact log|Q(rho)| and log|H(u*)| computed via scipy.sparse.linalg.splu.
    """
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    ln_x0 = float(np.log(x0))
    z = np.log(x / x0)
    extra = dict(extra) if extra is not None else {}
    if mean_spec.startswith("spline_") and "B" not in extra:
        B, knots = make_natural_spline_basis(z, K=mean_nparams(mean_spec))
        extra["B"] = B; extra["knots"] = knots

    A_c = A.tocsc().astype(float)
    deg = np.asarray(A_c.sum(axis=1)).ravel()
    L = (sp.diags(deg, format="csc") - A_c).tocsc()
    I_n = sp.eye(n, format="csc")

    # Precompute eigenvalues of L? No, splu takes 0.08s; cache log|Q(rho)| per rho
    q_cache = {}
    def get_Q(rho):
        rk = round(float(rho), 6)
        if rk not in q_cache:
            Q = ((1.0 - rho) * I_n + rho * L).tocsc()
            luQ = spla.splu(Q, permc_spec="MMD_AT_PLUS_A")
            ldQ = float(np.sum(np.log(np.abs(luQ.U.diagonal()))))
            q_cache[rk] = (Q, ldQ)
        return q_cache[rk]

    # Optional marginal variance correction diagnostic (computed once on request)
    fam = "nb2_het" if het else "nb2"
    # Quick base fit only if init_params is None
    km = mean_nparams(mean_spec, extra)
    kd = 2 if het else 1
    fix_zc = (mean_spec == "piecewise" and zc_fixed is not None)
    if init_params is None:
        base = fit_count_model(y, x, mean_spec=mean_spec, family=fam, x0=x0, extra=extra, n_starts=4)
        base_p = base["params"]
    else:
        base_p = None

    u_state = {"u": np.zeros(n)}

    def unpack(p):
        if fix_zc:
            pm = np.array([p[0], p[1], p[2], zc_fixed])
            pd_ = p[3:3 + kd]
            logit_rho, log_tau = p[3 + kd], p[4 + kd]
        else:
            pm = p[:km]
            pd_ = p[km:km + kd]
            logit_rho, log_tau = p[km + kd], p[km + kd + 1]
        rho = float(np.clip(expit(logit_rho), 1e-4, 0.999))
        tau = float(np.exp(np.clip(log_tau, -6.0, 8.0)))
        return pm, pd_, rho, tau

    def laplace_eval(p, return_details=False):
        pm, pd_, rho, tau = unpack(p)
        eta0 = np.clip(eval_log_mean(pm, z, ln_x0, mean_spec, extra), -25.0, 20.0)
        log_alpha = np.clip(pd_[0] + (pd_[1] * z if het else 0.0), -14.0, 8.0)
        r = np.exp(-log_alpha)
        Q, ldQ = get_Q(rho)
        tQ = (tau * Q).tocsc()

        u = u_state["u"].copy()
        # Global strictly concave Newton-Raphson with backtracking
        for it in range(30):
            eta = np.clip(eta0 + u, -25.0, 22.0)
            mu = np.exp(eta)
            rp_mu = r + mu
            g_ll = r * (y - mu) / rp_mu
            w = r * mu * (r + y) / (rp_mu * rp_mu)
            w = np.maximum(w, 1e-12)
            Qu = tQ @ u
            g = g_ll - Qu
            if np.max(np.abs(g)) < tol_u:
                break
            H = (tQ + sp.diags(w, format="csc")).tocsc()
            luH = spla.splu(H, permc_spec="MMD_AT_PLUS_A")
            step = luH.solve(g)
            # Backtracking line search
            f_cur = float(np.sum(logpmf_nb_logr(y, eta, -log_alpha))) - 0.5 * float(u @ Qu)
            alpha_ls = 1.0
            while alpha_ls > 1e-4:
                un = u + alpha_ls * step
                en = np.clip(eta0 + un, -25.0, 22.0)
                fn = float(np.sum(logpmf_nb_logr(y, en, -log_alpha))) - 0.5 * float(un @ (tQ @ un))
                if fn >= f_cur - 1e-10:
                    u = un
                    break
                alpha_ls *= 0.5
            else:
                break
        # Final Hessian & log-determinant at mode
        eta = np.clip(eta0 + u, -25.0, 22.0)
        mu = np.exp(eta)
        rp_mu = r + mu
        w = np.maximum(r * mu * (r + y) / (rp_mu * rp_mu), 1e-12)
        H = (tQ + sp.diags(w, format="csc")).tocsc()
        luH = spla.splu(H, permc_spec="MMD_AT_PLUS_A")
        ldH = float(np.sum(np.log(np.abs(luH.U.diagonal()))))
        ll_u = float(np.sum(logpmf_nb_logr(y, eta, -log_alpha)))
        quad = 0.5 * float(u @ (tQ @ u))
        lap_ll = ll_u - quad + 0.5 * n * np.log(tau) + 0.5 * ldQ - 0.5 * ldH
        u_state["u"] = u
        if return_details:
            return lap_ll, u, eta0, log_alpha, rho, tau, ll_u, quad, ldQ, ldH
        return -lap_ll if np.isfinite(lap_ll) else 1e30

    logit_rho0 = float(np.log(rho_init / (1.0 - rho_init)))
    if init_params is not None:
        p0 = np.asarray(init_params, dtype=float)
        bounds = (_mean_bounds(mean_spec, z, km)[:3] if fix_zc else _mean_bounds(mean_spec, z, km)) + ([(-12.0, 6.0), (-4.0, 4.0)] if het else [(-12.0, 6.0)]) + [(-6.0, 6.8), (-4.0, 6.0)]
    elif fix_zc:
        p0 = np.concatenate([base_p[:3], base_p[4:], [logit_rho0, log_tau_init]])
        bounds = _mean_bounds(mean_spec, z, km)[:3] + ([(-12.0, 6.0), (-4.0, 4.0)] if het else [(-12.0, 6.0)]) + [(-6.0, 6.8), (-4.0, 6.0)]
    else:
        p0 = np.concatenate([base_p, [logit_rho0, log_tau_init]])
        bounds = _mean_bounds(mean_spec, z, km) + ([(-12.0, 6.0), (-4.0, 4.0)] if het else [(-12.0, 6.0)]) + [(-6.0, 6.8), (-4.0, 6.0)]

    p0 = np.array([np.clip(p0[j], bounds[j][0] + 1e-4, bounds[j][1] - 1e-4) for j in range(len(p0))])
    res = minimize(
        laplace_eval, p0, method="L-BFGS-B", bounds=bounds,
        options={"ftol": ftol_opt, "gtol": gtol_opt, "eps": eps_opt, "maxiter": max_outer},
    )
    lap_ll, u, eta0, log_alpha, rho, tau, ll_u, quad, ldQ, ldH = laplace_eval(res.x, return_details=True)
    # Full parameter count k = len(p) + (1 if fix_zc else 0)
    k = len(res.x) + (1 if fix_zc else 0)
    if compute_se:
        se, cov, max_grad = numerical_se(laplace_eval, res.x, bounds, eps=2e-3)
    else:
        se = np.full(len(res.x), np.nan)
        cov = np.full((len(res.x), len(res.x)), np.nan)
        max_grad = float("nan")
    return {
        "mean_spec": mean_spec,
        "family": fam + "_leroux_car",
        "n": n, "k": k, "x0": x0,
        "params": res.x, "se": se, "cov": cov,
        "loglik": float(lap_ll),
        "aic": 2 * k - 2 * float(lap_ll),
        "bic": k * np.log(n) - 2 * float(lap_ll),
        "rho": float(rho), "tau": float(tau),
        "u": u, "u_sd": float(np.std(u)),
        "eta0": eta0, "log_alpha": log_alpha,
        "ll_u": float(ll_u), "quad": float(quad),
        "success": bool(res.success), "nit": int(res.nit), "max_grad": float(max_grad),
        "extra": extra, "zc_fixed": zc_fixed,
    }


def build_lowrank_matern32_basis(lat, lon, M=150, length_km=None, seed=0):
    """Low-rank spatial Matérn-3/2 GP basis via geographic k-means knots.

    Returns (Z_sp, knots_xyz, length_km) where prior is w ~ N(0, sigma_sp^2 * I_M),
    so u = Z_sp @ w has exact covariance sigma_sp^2 * K_nm K_mm^-1 K_mn.
    """
    xyz = latlon_to_xyz(lat, lon)
    km = KMeans(n_clusters=M, random_state=seed, n_init=10).fit(xyz)
    centers = km.cluster_centers_
    D_nm = cdist(xyz, centers)
    D_mm = cdist(centers, centers)
    if length_km is None:
        # Median nearest-knot spacing * 2.5
        np.fill_diagonal(D_mm, np.inf)
        med_nn = float(np.median(D_mm.min(axis=1)))
        np.fill_diagonal(D_mm, 0.0)
        length_km = max(150.0, 2.5 * med_nn)
    def matern32(d, ell):
        t = np.sqrt(3.0) * d / ell
        return (1.0 + t) * np.exp(-t)
    K_mm = matern32(D_mm, length_km) + 1e-6 * np.eye(M)
    K_nm = matern32(D_nm, length_km)
    L_mm = np.linalg.cholesky(K_mm)
    # Z_sp = K_nm @ L_mm^-T => Z_sp Z_sp^T = K_nm K_mm^-1 K_mn
    Z_sp = np.linalg.solve(L_mm, K_nm.T).T
    return Z_sp, centers, float(length_km)


def fit_lowrank_gp_nb2(
    y, x, Z_sp, mean_spec="power", het=True, x0=None, extra=None,
    is_samples=0, seed=0, zc_fixed=None,
):
    """Low-rank Spatial Matérn-3/2 GP NB2 / NB2-het GLMM via exact Laplace + optional IS check.

    u = Z_sp @ w, w ~ N(0, sigma_sp^2 * I_M).
    Because M <= 400, dense Cholesky gives exact sampling for Importance Sampling verification
    of the Laplace marginal log-likelihood!
    """
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n, M = Z_sp.shape
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    ln_x0 = float(np.log(x0))
    z = np.log(x / x0)
    extra = dict(extra) if extra is not None else {}
    if mean_spec.startswith("spline_") and "B" not in extra:
        B, knots = make_natural_spline_basis(z, K=mean_nparams(mean_spec))
        extra["B"] = B; extra["knots"] = knots
    fam = "nb2_het" if het else "nb2"
    base = fit_count_model(y, x, mean_spec=mean_spec, family=fam, x0=x0, extra=extra, n_starts=4)
    km = mean_nparams(mean_spec, extra)
    kd = 2 if het else 1
    fix_zc = (mean_spec == "piecewise" and zc_fixed is not None)
    w_state = {"w": np.zeros(M)}

    def unpack(p):
        if fix_zc:
            pm = np.array([p[0], p[1], p[2], zc_fixed])
            pd_ = p[3:3 + kd]
            log_sig = p[3 + kd]
        else:
            pm = p[:km]
            pd_ = p[km:km + kd]
            log_sig = p[km + kd]
        sig = float(np.exp(np.clip(log_sig, -6.0, 3.0)))
        return pm, pd_, sig

    def laplace_eval(p, return_details=False):
        pm, pd_, sig = unpack(p)
        tau = 1.0 / (sig * sig)
        eta0 = np.clip(eval_log_mean(pm, z, ln_x0, mean_spec, extra), -25.0, 20.0)
        log_alpha = np.clip(pd_[0] + (pd_[1] * z if het else 0.0), -14.0, 8.0)
        r = np.exp(-log_alpha)
        w_vec = w_state["w"].copy()
        for it in range(25):
            u = Z_sp @ w_vec
            eta = np.clip(eta0 + u, -25.0, 22.0)
            mu = np.exp(eta)
            rp_mu = r + mu
            g_ll = r * (y - mu) / rp_mu
            wt = np.maximum(r * mu * (r + y) / (rp_mu * rp_mu), 1e-12)
            g = Z_sp.T @ g_ll - tau * w_vec
            if np.max(np.abs(g)) < 1e-9:
                break
            H = (Z_sp.T * wt) @ Z_sp + tau * np.eye(M)
            step = np.linalg.solve(H, g)
            f_cur = float(np.sum(logpmf_nb_logr(y, eta, -log_alpha))) - 0.5 * tau * float(w_vec @ w_vec)
            als = 1.0
            while als > 1e-4:
                wn = w_vec + als * step
                en = np.clip(eta0 + Z_sp @ wn, -25.0, 22.0)
                fn = float(np.sum(logpmf_nb_logr(y, en, -log_alpha))) - 0.5 * tau * float(wn @ wn)
                if fn >= f_cur - 1e-10:
                    w_vec = wn
                    break
                als *= 0.5
            else:
                break
        u = Z_sp @ w_vec
        eta = np.clip(eta0 + u, -25.0, 22.0)
        mu = np.exp(eta)
        rp_mu = r + mu
        wt = np.maximum(r * mu * (r + y) / (rp_mu * rp_mu), 1e-12)
        H = (Z_sp.T * wt) @ Z_sp + tau * np.eye(M)
        L_H = np.linalg.cholesky(H)
        ldH = 2.0 * float(np.sum(np.log(np.diag(L_H))))
        ll_w = float(np.sum(logpmf_nb_logr(y, eta, -log_alpha)))
        quad = 0.5 * tau * float(w_vec @ w_vec)
        lap_ll = ll_w - quad + 0.5 * M * np.log(tau) - 0.5 * ldH
        w_state["w"] = w_vec
        if return_details:
            return lap_ll, w_vec, u, eta0, log_alpha, sig, L_H, ldH
        return -lap_ll if np.isfinite(lap_ll) else 1e30

    if fix_zc:
        p0 = np.concatenate([base["params"][:3], base["params"][4:], [np.log(0.4)]])
        bounds = _mean_bounds(mean_spec, z, km)[:3] + ([(-12.0, 6.0), (-4.0, 4.0)] if het else [(-12.0, 6.0)]) + [(-5.0, 2.5)]
    else:
        p0 = np.concatenate([base["params"], [np.log(0.4)]])
        bounds = _mean_bounds(mean_spec, z, km) + ([(-12.0, 6.0), (-4.0, 4.0)] if het else [(-12.0, 6.0)]) + [(-5.0, 2.5)]
    p0 = np.array([np.clip(p0[j], bounds[j][0] + 1e-4, bounds[j][1] - 1e-4) for j in range(len(p0))])
    res = minimize(laplace_eval, p0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-9, "gtol": 1e-4, "eps": 1e-4, "maxiter": 150})
    lap_ll, w_vec, u, eta0, log_alpha, sig, L_H, ldH = laplace_eval(res.x, return_details=True)

    # Exact Importance Sampling check of Laplace marginal log-likelihood!
    is_ll = None
    is_se = None
    is_ess = None
    if is_samples > 0:
        rng = np.random.default_rng(seed)
        tau = 1.0 / (sig * sig)
        r = np.exp(-log_alpha)
        # Proposal q(w) = N(w*, H^-1) = w* + L_H^-T eps
        # log q(w) = -M/2 log(2pi) + 0.5*ldH - 0.5 ||eps||^2
        # log p(w) = -M/2 log(2pi) + M/2 log(tau) - 0.5*tau ||w||^2
        log_weights = np.empty(is_samples)
        for s in range(is_samples):
            eps_v = rng.standard_normal(M)
            dw = np.linalg.solve(L_H.T, eps_v)
            ws = w_vec + dw
            es = np.clip(eta0 + Z_sp @ ws, -25.0, 22.0)
            ll_s = float(np.sum(logpmf_nb_logr(y, es, -log_alpha)))
            log_p_w = 0.5 * M * np.log(tau) - 0.5 * tau * float(ws @ ws)
            log_q_w = 0.5 * ldH - 0.5 * float(eps_v @ eps_v)
            log_weights[s] = ll_s + log_p_w - log_q_w
        lw_max = np.max(log_weights)
        w_norm = np.exp(log_weights - lw_max)
        is_ll = float(lw_max + np.log(np.mean(w_norm)))
        # Delta-method SE of log mean
        cv = np.std(w_norm, ddof=1) / np.mean(w_norm)
        is_se = float(cv / np.sqrt(is_samples))
        is_ess = float((np.sum(w_norm) ** 2) / np.sum(w_norm ** 2))

    k = len(res.x) + (1 if fix_zc else 0)
    se, cov, max_grad = numerical_se(laplace_eval, res.x, bounds, eps=1e-3)
    return {
        "mean_spec": mean_spec, "family": fam + f"_lrGP_M{M}", "M": M,
        "n": n, "k": k, "x0": x0, "params": res.x, "se": se, "cov": cov,
        "loglik": float(lap_ll), "aic": 2 * k - 2 * float(lap_ll), "bic": k * np.log(n) - 2 * float(lap_ll),
        "sigma_sp": float(sig), "u": u, "u_sd": float(np.std(u)),
        "eta0": eta0, "log_alpha": log_alpha,
        "is_ll": is_ll, "is_se": is_se, "is_ess": is_ess,
        "success": bool(res.success), "max_grad": float(max_grad), "extra": extra,
    }


def fit_lowrank_gp_cont(y, x, Z_sp, mean_spec="power", x0=None, extra=None):
    """Low-rank Spatial Matérn-3/2 GP for Log-Normal continuous positive data (e.g. GDP).

    Exact closed-form marginal likelihood (no Laplace approximation needed!):
    log y ~ N(log m0(x) - 0.5*sig2, sig_sp^2 * Z Z^T + sig2 * I),
    using Woodbury / Sylvester determinant identity in M x M!
    """
    y = np.asarray(y, dtype=float)
    ly = np.log(y)
    x = np.asarray(x, dtype=float)
    n, M = Z_sp.shape
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    ln_x0 = float(np.log(x0))
    z = np.log(x / x0)
    extra = dict(extra) if extra is not None else {}
    if mean_spec.startswith("spline_") and "B" not in extra:
        B, knots = make_natural_spline_basis(z, K=mean_nparams(mean_spec))
        extra["B"] = B; extra["knots"] = knots
    km = mean_nparams(mean_spec, extra)
    ZtZ = Z_sp.T @ Z_sp
    base = fit_cont_model(y, x, mean_spec=mean_spec, family="lognormal_z", x0=x0, extra=extra)
    p0 = np.concatenate([base["params"], [np.log(0.3)]])
    bounds = _mean_bounds(mean_spec, z, km) + [(-12.0, 6.0), (-4.0, 4.0), (-6.0, 3.0)]

    def nll(p):
        pm = p[:km]
        g0, g1, log_sig_sp = p[km], p[km + 1], p[km + 2]
        sig2 = np.exp(np.clip(g0 + g1 * z, -12.0, 6.0))
        inv_s2 = 1.0 / sig2
        tau_sp = np.exp(-2.0 * np.clip(log_sig_sp, -6.0, 3.0))
        # E[y] = m0(x) => mu_ln = log_m0 - 0.5 * (sig2 + sig_sp^2 * ||Z_i||^2)
        u_var = np.exp(2.0 * np.clip(log_sig_sp, -6.0, 3.0)) * np.sum(Z_sp * Z_sp, axis=1)
        mu_ln = eval_log_mean(pm, z, ln_x0, mean_spec, extra) - 0.5 * (sig2 + u_var)
        r = ly - mu_ln
        # Sigma = D + tau_sp^-1 Z Z^T; log|Sigma| = sum log D + log|I + tau_sp^-1 Z^T D^-1 Z|
        C = (Z_sp.T * inv_s2) @ Z_sp + tau_sp * np.eye(M)
        L_C = np.linalg.cholesky(C)
        ld_S = float(np.sum(np.log(sig2))) + 2.0 * float(np.sum(np.log(np.diag(L_C)))) - M * np.log(tau_sp)
        Ztr = Z_sp.T @ (r * inv_s2)
        v = np.linalg.solve(L_C, Ztr)
        quad = float(np.sum(r * r * inv_s2) - np.sum(v * v))
        ll = -0.5 * (n * np.log(2.0 * np.pi) + ld_S + quad) - float(np.sum(ly))
        return -ll if np.isfinite(ll) else 1e30

    p0 = np.array([np.clip(p0[j], bounds[j][0] + 1e-4, bounds[j][1] - 1e-4) for j in range(len(p0))])
    res = minimize(nll, p0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-11, "gtol": 1e-6, "maxiter": 1000})
    ll = -float(res.fun)
    k = len(res.x)
    se, cov, max_grad = numerical_se(nll, res.x, bounds)
    return {
        "mean_spec": mean_spec, "family": f"lognormal_z_lrGP_M{M}", "M": M,
        "n": n, "k": k, "x0": x0, "params": res.x, "se": se, "cov": cov,
        "loglik": ll, "aic": 2 * k - 2 * ll, "bic": k * np.log(n) - 2 * ll,
        "sigma_sp": float(np.exp(res.x[km + 2])),
        "success": bool(res.success), "max_grad": float(max_grad), "extra": extra,
    }
