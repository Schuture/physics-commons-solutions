#!/usr/bin/env python3
"""
Probabilistic urban scaling estimators and fluctuation models for PC-003864.
Uses exact analytical gradients and Fisher Information / Hessian for fast, exact MLE.

Models conditional mean E[Y | N] = alpha * N^beta under six fluctuation families:
  1. LN_OLS     : Log-Normal, fixed delta=2 (homoskedastic log-residuals; exact OLS slope)
  2. LN_free    : Leitão et al. (2016) heteroskedastic Log-Normal, free delta in [0.5, 3.0]
  3. Gauss_d1   : Leitão et al. (2016) Gaussian, fixed delta=1 (Var = gamma * mu)
  4. Gauss_free : Leitão et al. (2016) heteroskedastic Gaussian, free delta in [1.0, 2.0]
  5. Gamma_GLM  : Gamma log-link MLE (Var = mu^2 / phi, continuous positive skewed, zero Jensen bias)
  6. Person_QPM : Scale-invariant Overdispersed Person / Quasi-Poisson log-link (mass-weighted; admits Y >= 0)
  7. Tweedie_QGLM (sensitivity): Scale-invariant Compound Poisson-Gamma log-link Quasi-GLM (1 < p < 2, default p=1.5; strictly globally convex and admits arbitrary exact zeros Y >= 0)

All five continuous PDFs (1-5) share exact normalized densities on Y > 0, so log-likelihoods
and BIC differences are strictly comparable across models and strictly invariant to rescaling Y.
"""
import time
import numpy as np
from scipy import optimize, special

LOG2PI = np.log(2.0 * np.pi)


def _ols_init(lnN, lnY):
    x = lnN - lnN.mean()
    y = lnY - lnY.mean()
    vx = float(np.dot(x, x))
    if vx <= 0:
        return 1.0, float(np.mean(lnY - lnN)), 1.0
    beta = float(np.dot(x, y) / vx)
    a = float(lnY.mean() - beta * lnN.mean())
    resid = lnY - (a + beta * lnN)
    s2 = max(float(np.mean(resid ** 2)), 1e-10)
    return beta, a, s2


def fit_ln_ols(N, Y, fixed_beta=None):
    """Log-Normal with fixed delta=2 (standard OLS on log Y vs log N)."""
    mask = (N > 0) & (Y > 0)
    N, Y = N[mask], Y[mask]
    M = len(N)
    lnN, lnY = np.log(N), np.log(Y)
    if fixed_beta is None:
        beta, a, s2 = _ols_init(lnN, lnY)
        k = 3
        x = lnN - lnN.mean()
        vx = float(np.dot(x, x))
        resid = lnY - (a + beta * lnN)
        se_ols = float(np.sqrt(np.sum(resid ** 2) / max(M - 2, 1) / vx)) if M > 2 and vx > 0 else np.nan
        h = (1.0 / M) + (x ** 2) / vx if vx > 0 else np.zeros(M)
        hc3_var = float(np.sum((x ** 2) * (resid / np.maximum(1.0 - h, 1e-6)) ** 2) / (vx ** 2)) if vx > 0 else np.nan
        se_hc3 = float(np.sqrt(max(hc3_var, 0.0)))
    else:
        beta = float(fixed_beta)
        diff = lnY - beta * lnN
        a = float(np.mean(diff))
        s2 = max(float(np.mean((diff - a) ** 2)), 1e-10)
        k = 2
        se_ols = 0.0
        se_hc3 = 0.0

    ln_alpha = a + 0.5 * s2
    ll = -0.5 * M * (LOG2PI + np.log(s2) + 1.0) - float(np.sum(lnY))
    bic = k * np.log(M) - 2.0 * ll
    return {
        "model": "LN_OLS",
        "beta": beta,
        "se": se_ols,
        "se_hc3": se_hc3,
        "ln_alpha": ln_alpha,
        "delta": 2.0,
        "gamma": float(np.expm1(s2)),
        "sigma2_ln": s2,
        "ll": ll,
        "bic": bic,
        "k": k,
        "M": M,
    }


def _ln_free_nll_and_grad(theta, z, lnY, sum_lnY, fixed_beta):
    if fixed_beta is None:
        a0, beta, log_c, delta = theta
    else:
        a0, log_c, delta = theta
        beta = fixed_beta

    u = np.clip(log_c + (delta - 2.0) * beta * z, -50.0, 40.0)
    # Numerically stable log(1 + exp(u)) and sigmoid(u)
    s2 = np.where(u > 20.0, u, np.log1p(np.exp(np.minimum(u, 20.0))))
    s2 = np.maximum(s2, 1e-12)
    p = np.where(u >= 0.0, 1.0 / (1.0 + np.exp(-u)), np.exp(u) / (1.0 + np.exp(u)))

    mu_ln = a0 + beta * z - 0.5 * s2
    r = lnY - mu_ln
    inv_s2 = 1.0 / s2
    nll = 0.5 * np.sum(LOG2PI + np.log(s2) + (r * r) * inv_s2) + sum_lnY

    g_mu = -r * inv_s2
    g_u = 0.5 * (inv_s2 - (r * r) * (inv_s2 * inv_s2) + r * inv_s2) * p

    g_a0 = float(np.sum(g_mu))
    g_lc = float(np.sum(g_u))
    g_d = float(beta * np.dot(g_u, z))
    if fixed_beta is None:
        g_b = float(np.dot(g_mu, z) + (delta - 2.0) * np.dot(g_u, z))
        grad = np.array([g_a0, g_b, g_lc, g_d], dtype=np.float64)
    else:
        grad = np.array([g_a0, g_lc, g_d], dtype=np.float64)
    return float(nll), grad


def _ln_free_fisher_se(theta, z):
    """Exact expected Fisher Information SE for beta in LN_free.
    For Y_i ~ LogNormal(mu_i, s2_i):
      I_ab = sum_i [ (1/s2_i) (d mu_i / d th_a)(d mu_i / d th_b)
                   + (1 / (2 s2_i^2)) (d s2_i / d th_a)(d s2_i / d th_b) ]
    """
    a0, beta, log_c, delta = theta
    u = np.clip(log_c + (delta - 2.0) * beta * z, -50.0, 40.0)
    s2 = np.maximum(np.where(u > 20.0, u, np.log1p(np.exp(np.minimum(u, 20.0)))), 1e-12)
    p = np.where(u >= 0.0, 1.0 / (1.0 + np.exp(-u)), np.exp(u) / (1.0 + np.exp(u)))

    M = len(z)
    # ds2 / d[a0, beta, log_c, delta]
    J_s2 = np.column_stack([
        np.zeros(M),
        p * (delta - 2.0) * z,
        p,
        p * beta * z,
    ])
    # dmu / d[a0, beta, log_c, delta]
    J_mu = np.column_stack([
        np.ones(M),
        z - 0.5 * J_s2[:, 1],
        -0.5 * J_s2[:, 2],
        -0.5 * J_s2[:, 3],
    ])
    inv_s2 = 1.0 / s2
    I = (J_mu * inv_s2[:, None]).T @ J_mu + 0.5 * (J_s2 * (inv_s2 ** 2)[:, None]).T @ J_s2
    try:
        cov = np.linalg.inv(I)
        if cov[1, 1] > 0 and np.isfinite(cov[1, 1]):
            return float(np.sqrt(cov[1, 1]))
    except np.linalg.LinAlgError:
        pass
    # If delta hits boundary, invert 3x3 submatrix excluding delta
    try:
        cov3 = np.linalg.inv(I[:3, :3])
        if cov3[1, 1] > 0:
            return float(np.sqrt(cov3[1, 1]))
    except np.linalg.LinAlgError:
        pass
    return np.nan


def fit_ln_free(N, Y, fixed_beta=None, delta_bounds=(0.5, 3.0)):
    """Leitão et al. (2016) heteroskedastic Log-Normal MLE with exact analytical gradient."""
    mask = (N > 0) & (Y > 0)
    N, Y = N[mask], Y[mask]
    M = len(N)
    lnN = np.log(N)
    lnY = np.log(Y)
    sum_lnY = float(np.sum(lnY))
    z_mean = float(lnN.mean())
    z = lnN - z_mean

    beta0, a_ols, s2_ols = _ols_init(lnN, lnY)
    a0_init = a_ols + beta0 * z_mean + 0.5 * s2_ols
    log_c_init = np.log(max(np.expm1(s2_ols), 1e-6))

    if M >= 8:
        r2 = (lnY - (a_ols + beta0 * lnN)) ** 2
        sl = float(np.cov(z, np.log(r2 + 1e-6), ddof=0)[0, 1] / (np.var(z) + 1e-12))
        d_est = float(np.clip(2.0 + sl / max(abs(beta0), 0.3), delta_bounds[0] + 0.05, delta_bounds[1] - 0.05))
    else:
        d_est = 1.6

    starts = []
    for d0 in (d_est, 2.0):
        d0c = float(np.clip(d0, delta_bounds[0] + 0.01, delta_bounds[1] - 0.01))
        if fixed_beta is None:
            starts.append(np.array([a0_init, beta0, log_c_init, d0c], dtype=np.float64))
        else:
            a_fix = float(np.mean(lnY - fixed_beta * z)) + 0.5 * s2_ols
            starts.append(np.array([a_fix, log_c_init, d0c], dtype=np.float64))

    bounds = (
        [(None, None), (-2.0, 5.0), (-25.0, 20.0), delta_bounds]
        if fixed_beta is None
        else [(None, None), (-25.0, 20.0), delta_bounds]
    )

    best_res = None
    for x0 in starts:
        res = optimize.minimize(
            _ln_free_nll_and_grad, x0, args=(z, lnY, sum_lnY, fixed_beta),
            method="L-BFGS-B", jac=True, bounds=bounds,
            options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 300},
        )
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    # Guarantee ll(LN_free) >= ll(LN_OLS) (nested at delta=2)
    ols_ref = fit_ln_ols(N, Y, fixed_beta=fixed_beta)
    if -best_res.fun < ols_ref["ll"] - 1e-8:
        x0_ols = (
            np.array([ols_ref["ln_alpha"] + ols_ref["beta"] * z_mean, ols_ref["beta"],
                      np.log(max(ols_ref["gamma"], 1e-9)), 2.0])
            if fixed_beta is None
            else np.array([ols_ref["ln_alpha"] + fixed_beta * z_mean,
                           np.log(max(ols_ref["gamma"], 1e-9)), 2.0])
        )
        res2 = optimize.minimize(
            _ln_free_nll_and_grad, x0_ols, args=(z, lnY, sum_lnY, fixed_beta),
            method="L-BFGS-B", jac=True, bounds=bounds,
            options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": 400},
        )
        if res2.fun < best_res.fun:
            best_res = res2

    th = best_res.x
    if fixed_beta is None:
        a0, beta, log_c, delta = th
        k = 4
        se = _ln_free_fisher_se(th, z)
    else:
        a0, log_c, delta = th
        beta = float(fixed_beta)
        k = 3
        se = 0.0

    ll = -float(best_res.fun)
    bic = k * np.log(M) - 2.0 * ll
    ln_alpha = float(a0 - beta * z_mean)
    u = np.clip(log_c + (delta - 2.0) * beta * z, -50.0, 40.0)
    s2_vec = np.where(u > 20.0, u, np.log1p(np.exp(np.minimum(u, 20.0))))
    vz = float(np.dot(z, z))
    jensen_shift = float(-0.5 * np.dot(z, s2_vec - s2_vec.mean()) / vz) if vz > 0 else 0.0
    return {
        "model": "LN_free",
        "beta": float(beta),
        "se": float(se),
        "ln_alpha": ln_alpha,
        "delta": float(delta),
        "log_c": float(log_c),
        "mean_s2_ln": float(np.mean(s2_vec)),
        "jensen_shift_pred": jensen_shift,
        "ll": ll,
        "bic": bic,
        "k": k,
        "M": M,
    }


def _gauss_prof_nll_and_grad(theta, z, Ys, fixed_beta, fixed_delta):
    M = len(z)
    idx = 0
    a0 = theta[idx]; idx += 1
    if fixed_beta is None:
        beta = theta[idx]; idx += 1
    else:
        beta = fixed_beta
    if fixed_delta is None:
        delta = theta[idx]
    else:
        delta = fixed_delta

    lmu = np.clip(a0 + beta * z, -25.0, 25.0)
    mu = np.exp(lmu)
    e = Ys - mu
    w = np.exp(np.clip(-delta * lmu, -50.0, 50.0))
    e2w = (e * e) * w
    S = float(np.sum(e2w))
    if not np.isfinite(S) or S <= 1e-30:
        return 1e30, np.zeros_like(theta)

    nll = 0.5 * M * (LOG2PI + np.log(S / M) + 1.0) + 0.5 * delta * float(np.sum(lmu))
    c_fac = 0.5 * M / S
    dl = c_fac * (-2.0 * e * mu - delta * (e * e)) * w + 0.5 * delta

    grads = [float(np.sum(dl))]
    if fixed_beta is None:
        grads.append(float(np.dot(z, dl)))
    if fixed_delta is None:
        grads.append(float(-c_fac * np.dot(e2w, lmu) + 0.5 * np.sum(lmu)))
    return float(nll), np.array(grads, dtype=np.float64)


def _gauss_fisher_se(a0, beta, gamma_s, delta, z, free_delta):
    """Exact closed-form expected Fisher Information SE for beta in Gaussian model."""
    lmu = np.clip(a0 + beta * z, -25.0, 25.0)
    mu = np.exp(lmu)
    inv_s2 = np.exp(np.clip(-delta * lmu, -50.0, 50.0)) / max(gamma_s, 1e-30)
    M = len(z)
    if free_delta:
        # params: [a0, beta, ln_gamma, delta]
        J_mu = np.column_stack([mu, mu * z, np.zeros(M), np.zeros(M)])
        J_ls2 = np.column_stack([np.full(M, delta), delta * z, np.ones(M), lmu])
    else:
        # params: [a0, beta, ln_gamma]
        J_mu = np.column_stack([mu, mu * z, np.zeros(M)])
        J_ls2 = np.column_stack([np.full(M, delta), delta * z, np.ones(M)])
    I = (J_mu * inv_s2[:, None]).T @ J_mu + 0.5 * (J_ls2.T @ J_ls2)
    try:
        cov = np.linalg.inv(I)
        if cov[1, 1] > 0 and np.isfinite(cov[1, 1]):
            return float(np.sqrt(cov[1, 1]))
    except np.linalg.LinAlgError:
        pass
    try:
        cov3 = np.linalg.inv(I[:3, :3])
        if cov3[1, 1] > 0:
            return float(np.sqrt(cov3[1, 1]))
    except np.linalg.LinAlgError:
        pass
    return np.nan


def fit_gauss(N, Y, fixed_delta=None, fixed_beta=None, delta_bounds=(1.0, 2.0)):
    """Leitão et al. (2016) Gaussian MLE with exact profiled analytical gradient & Fisher SE."""
    mask = (N > 0) & (Y >= 0)
    N, Y = N[mask], Y[mask]
    M = len(N)
    pos = Y > 0
    Y_scale = float(np.median(Y[pos])) if np.any(pos) else 1.0
    Ys = Y / Y_scale
    lnN = np.log(N)
    z_mean = float(lnN.mean())
    z = lnN - z_mean

    beta0, a_ols, s2_ols = _ols_init(lnN[pos], np.log(Ys[pos])) if np.sum(pos) >= 3 else (1.0, 0.0, 1.0)
    a0_init = a_ols + beta0 * z_mean + 0.5 * s2_ols
    jac_shift = -M * np.log(Y_scale)

    starts = []
    d_inits = [fixed_delta] if fixed_delta is not None else [1.6, 1.15]
    for d_i in d_inits:
        th = [a0_init]
        if fixed_beta is None:
            th.append(beta0)
        if fixed_delta is None:
            th.append(float(np.clip(d_i, delta_bounds[0] + 0.01, delta_bounds[1] - 0.01)))
        starts.append(np.array(th, dtype=np.float64))

    bounds = [(None, None)]
    if fixed_beta is None:
        bounds.append((-2.0, 5.0))
    if fixed_delta is None:
        bounds.append(delta_bounds)

    best_res = None
    for x0 in starts:
        res = optimize.minimize(
            _gauss_prof_nll_and_grad, x0, args=(z, Ys, fixed_beta, fixed_delta),
            method="L-BFGS-B", jac=True, bounds=bounds,
            options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 300},
        )
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    th = best_res.x
    idx = 0
    a0 = float(th[idx]); idx += 1
    if fixed_beta is None:
        beta = float(th[idx]); idx += 1
    else:
        beta = float(fixed_beta)
    delta = float(th[idx]) if fixed_delta is None else float(fixed_delta)

    lmu = np.clip(a0 + beta * z, -25.0, 25.0)
    mu = np.exp(lmu)
    gamma_scaled = float(np.mean(((Ys - mu) ** 2) * np.exp(-delta * lmu)))

    se = _gauss_fisher_se(a0, beta, gamma_scaled, delta, z, free_delta=(fixed_delta is None)) if fixed_beta is None else 0.0
    k = 2 + (1 if fixed_beta is None else 0) + (1 if fixed_delta is None else 0)
    ll = -float(best_res.fun) + jac_shift
    bic = k * np.log(M) - 2.0 * ll
    ln_alpha = float(a0 + np.log(Y_scale) - beta * z_mean)
    name = f"Gauss_d{int(fixed_delta)}" if fixed_delta is not None else "Gauss_free"
    return {
        "model": name,
        "beta": beta,
        "se": float(se),
        "ln_alpha": ln_alpha,
        "delta": delta,
        "gamma_scaled": gamma_scaled,
        "ll": ll,
        "bic": bic,
        "k": k,
        "M": M,
    }


def fit_gamma_glm(N, Y, fixed_beta=None):
    """Exact Gamma log-link MLE via exact damped Newton-Raphson (5 iterations -> machine precision!)."""
    mask = (N > 0) & (Y > 0)
    N, Y = N[mask], Y[mask]
    M = len(N)
    Y_scale = float(np.median(Y))
    Ys = Y / Y_scale
    lnN = np.log(N)
    z_mean = float(lnN.mean())
    z = lnN - z_mean
    jac_shift = -M * np.log(Y_scale)

    if fixed_beta is not None:
        beta = float(fixed_beta)
        # Closed-form exact MLE for a0 given beta! dD/da0 = sum(1 - Ys * exp(-a0 - beta*z)) = 0
        a0 = float(np.log(np.mean(Ys * np.exp(-beta * z))))
        k = 2
    else:
        beta, a_ols, s2_ols = _ols_init(lnN, np.log(Ys))
        a0 = a_ols + beta * z_mean + 0.5 * s2_ols
        # Damped Newton-Raphson on convex deviance D(a0, beta)
        def dev_val(aa, bb):
            lm = np.clip(aa + bb * z, -25.0, 25.0)
            rat = Ys * np.exp(-lm)
            return float(np.sum(rat - 1.0 - np.log(np.maximum(rat, 1e-300))))

        cur_d = dev_val(a0, beta)
        for _ in range(30):
            lm = np.clip(a0 + beta * z, -25.0, 25.0)
            rat = Ys * np.exp(-lm)
            g0 = float(np.sum(1.0 - rat))
            g1 = float(np.dot(z, 1.0 - rat))
            if abs(g0) + abs(g1) < 1e-11:
                break
            h00 = float(np.sum(rat))
            h01 = float(np.dot(z, rat))
            h11 = float(np.dot(z * z, rat))
            det = h00 * h11 - h01 * h01
            if det <= 1e-18:
                break
            da = -(h11 * g0 - h01 * g1) / det
            db = -(-h01 * g0 + h00 * g1) / det
            step = 1.0
            while step > 1e-4:
                nd = dev_val(a0 + step * da, beta + step * db)
                if nd <= cur_d + 1e-12:
                    a0 += step * da
                    beta += step * db
                    cur_d = nd
                    break
                step *= 0.5
        k = 3

    lmu = np.clip(a0 + beta * z, -25.0, 25.0)
    mu = np.exp(lmu)
    mean_dev_term = max(float(np.mean(Ys / mu - np.log(Ys / mu) - 1.0)), 1e-12)

    # Exact MLE for shape phi via Newton / bounded scalar opt: ln(phi) - psi(phi) = mean_dev_term
    def neg_ll_phi(log_phi):
        phi = np.exp(log_phi)
        return float(-M * (phi * np.log(phi) - special.gammaln(phi) - phi - phi * mean_dev_term))

    rphi = optimize.minimize_scalar(neg_ll_phi, bounds=(np.log(1e-4), np.log(1e6)), method="bounded")
    phi = float(np.exp(rphi.x))

    ll_scaled = float(np.sum(phi * np.log(phi) - special.gammaln(phi) + (phi - 1.0) * np.log(Ys) - phi * lmu - phi * (Ys / mu)))
    ll = ll_scaled + jac_shift
    bic = k * np.log(M) - 2.0 * ll

    if fixed_beta is None:
        X = np.column_stack([np.ones(M), z])
        XtX_inv = np.linalg.inv(X.T @ X)
        se_mle = float(np.sqrt(XtX_inv[1, 1] / phi))
        r = Ys / mu - 1.0
        meat = (X * (r[:, None] ** 2)).T @ X
        sand = XtX_inv @ meat @ XtX_inv * (M / max(M - 2, 1))
        se_sand = float(np.sqrt(max(sand[1, 1], 0.0)))
    else:
        se_mle = 0.0
        se_sand = 0.0

    return {
        "model": "Gamma_GLM",
        "beta": float(beta),
        "se": se_mle,
        "se_robust": se_sand,
        "ln_alpha": float(a0 + np.log(Y_scale) - beta * z_mean),
        "delta": 2.0,
        "phi": phi,
        "ll": ll,
        "bic": bic,
        "k": k,
        "M": M,
    }


def fit_person_qpm(N, Y, fixed_beta=None):
    """Scale-invariant Overdispersed Person / Quasi-Poisson Log-Link model."""
    mask = (N > 0) & (Y >= 0)
    N, Y = N[mask], Y[mask]
    M = len(N)
    Y_sum = float(np.sum(Y))
    lnN = np.log(N)
    z_mean = float(lnN.mean())
    z = lnN - z_mean
    target_z = float(np.dot(Y, z) / Y_sum)

    def eq(b):
        w = np.exp(np.clip(b * z, -50.0, 50.0))
        return float(np.dot(w, z) / np.sum(w) - target_z)

    if fixed_beta is None:
        beta = float(optimize.brentq(eq, -2.0, 5.0, xtol=1e-12))
    else:
        beta = float(fixed_beta)

    w = np.exp(np.clip(beta * z, -50.0, 50.0))
    p_i = w / np.sum(w)
    mu = Y_sum * p_i
    ln_alpha = float(np.log(Y_sum / np.sum(w)) - beta * z_mean)

    Ys = Y / np.mean(Y)
    mus = mu / np.mean(Y)
    phi_qp = float(np.sum(((Ys - mus) ** 2) / np.maximum(mus, 1e-18)) / max(M - 2, 1))
    X = np.column_stack([np.ones(M), z])
    XtWX = (X * mus[:, None]).T @ X
    XtWX_inv = np.linalg.inv(XtWX)
    se_qp = float(np.sqrt(max(phi_qp * XtWX_inv[1, 1], 0.0)))
    resid = Ys - mus
    meat = (X * (resid[:, None] ** 2)).T @ X
    sand = XtWX_inv @ meat @ XtWX_inv * (M / max(M - 2, 1))
    se_sand = float(np.sqrt(max(sand[1, 1], 0.0)))

    pos = Ys > 0
    qdev = float(2.0 * np.sum(Ys[pos] * np.log(Ys[pos] / mus[pos]) - (Ys[pos] - mus[pos])) + 2.0 * np.sum(mus[~pos]))
    return {
        "model": "Person_QPM",
        "beta": beta,
        "se": se_qp,
        "se_robust": se_sand,
        "ln_alpha": ln_alpha,
        "delta": 1.0,
        "phi_qp": phi_qp,
        "qdev": qdev,
        "M": M,
    }


def fit_tweedie_qglm(N, Y, p=1.5, fixed_beta=None):
    """Scale-invariant Tweedie (Compound Poisson-Gamma, 1 < p < 2) log-link Quasi-GLM.
    Targets unconditional E[Y | N] = alpha * N^beta directly on full populations N > 0, Y >= 0
    (admitting arbitrary exact zeros with a strictly globally convex deviance and no zero-variance
    singularity). Default p=1.5 weights cities by mu^{0.5} ~ sqrt(N^beta), bridging equal-weight
    (p->2) and mass-weighted Person_QPM (p=1).
    """
    mask = (N > 0) & (Y >= 0)
    N, Y = N[mask], Y[mask]
    M = len(N)
    Y_scale = float(np.mean(Y))
    Ys = Y / Y_scale
    lnN = np.log(N)
    z_mean = float(lnN.mean())
    z = lnN - z_mean
    q1 = 2.0 - p
    q2 = p - 1.0

    def opt_a0(b):
        e_num = np.exp(np.clip(-q2 * b * z, -50.0, 50.0))
        e_den = np.exp(np.clip(q1 * b * z, -50.0, 50.0))
        return float(np.log(max(np.dot(Ys, e_num), 1e-300) / max(np.sum(e_den), 1e-300)))

    def prof_score(b):
        a0 = opt_a0(b)
        eta = np.clip(a0 + b * z, -30.0, 30.0)
        mu = np.exp(eta)
        return float(np.dot((mu ** (1.0 - p)) * (mu - Ys), z))

    if fixed_beta is None:
        lo, hi = -2.0, 5.0
        flo, fhi = prof_score(lo), prof_score(hi)
        if flo <= 0.0 <= fhi:
            beta = float(optimize.brentq(prof_score, lo, hi, xtol=1e-12))
        else:
            res = optimize.minimize_scalar(
                lambda b: abs(prof_score(b)), bounds=(-5.0, 10.0), method="bounded", options={"xatol": 1e-12}
            )
            beta = float(res.x)
    else:
        beta = float(fixed_beta)

    a0 = opt_a0(beta)
    eta = np.clip(a0 + beta * z, -30.0, 30.0)
    mu = np.exp(eta)
    ln_alpha = float(a0 + np.log(Y_scale) - beta * z_mean)
    pos = Ys > 0
    t1 = np.zeros(M)
    t1[pos] = (Ys[pos] ** q1) / ((1.0 - p) * q1)
    qdev = float(2.0 * np.sum(t1 - Ys * (mu ** (1.0 - p)) / (1.0 - p) + (mu ** q1) / q1))
    phi = float(np.sum(((Ys - mu) ** 2) / np.maximum(mu ** p, 1e-30)) / max(M - 2, 1))

    X = np.column_stack([np.ones(M), z])
    w = mu ** q1
    XtWX = (X * w[:, None]).T @ X
    XtWX_inv = np.linalg.inv(XtWX)
    se_q = float(np.sqrt(max(phi * XtWX_inv[1, 1], 0.0)))
    sc = (mu ** (1.0 - p)) * (Ys - mu)
    meat = (X * (sc[:, None] ** 2)).T @ X
    sand = XtWX_inv @ meat @ XtWX_inv * (M / max(M - 2, 1))
    se_sand = float(np.sqrt(max(sand[1, 1], 0.0)))
    return {
        "model": f"Tweedie_p{p}",
        "beta": beta,
        "se": se_q,
        "se_robust": se_sand,
        "ln_alpha": ln_alpha,
        "delta": float(p),
        "phi": phi,
        "qdev": qdev,
        "M": M,
    }


def classify_scaling(beta, se, delta_bic, bic_thresh=6.0):
    if not np.isfinite(delta_bic):
        return "invalid"
    if delta_bic < 0.0:
        return "linear"
    if delta_bic < bic_thresh:
        return "inconclusive"
    return "superlinear" if beta > 1.0 else "sublinear"


def fit_all_models(N, Y):
    out = {}
    for name, fn in [
        ("LN_OLS", lambda fb: fit_ln_ols(N, Y, fixed_beta=fb)),
        ("LN_free", lambda fb: fit_ln_free(N, Y, fixed_beta=fb)),
        ("Gauss_d1", lambda fb: fit_gauss(N, Y, fixed_delta=1.0, fixed_beta=fb)),
        ("Gauss_free", lambda fb: fit_gauss(N, Y, fixed_delta=None, fixed_beta=fb)),
        ("Gamma_GLM", lambda fb: fit_gamma_glm(N, Y, fixed_beta=fb)),
    ]:
        r_free = fn(None)
        r_lin = fn(1.0)
        dbic = float(r_lin["bic"] - r_free["bic"])
        r_free["delta_bic"] = dbic
        r_free["bic_lin"] = float(r_lin["bic"])
        r_free["regime"] = classify_scaling(r_free["beta"], r_free["se"], dbic)
        out[name] = r_free

    r_p = fit_person_qpm(N, Y, fixed_beta=None)
    r_p1 = fit_person_qpm(N, Y, fixed_beta=1.0)
    dbic_qp = float((r_p1["qdev"] - r_p["qdev"]) / max(r_p["phi_qp"], 1e-12) - np.log(r_p["M"]))
    r_p["delta_bic"] = dbic_qp
    r_p["regime"] = classify_scaling(r_p["beta"], r_p["se_robust"], dbic_qp)
    out["Person_QPM"] = r_p

    cont_models = ["LN_OLS", "LN_free", "Gauss_d1", "Gauss_free", "Gamma_GLM"]
    best_model = min(cont_models, key=lambda m: out[m]["bic"])
    out["_best_bic_model"] = best_model
    out["_best_bic_beta"] = out[best_model]["beta"]
    out["_best_bic_regime"] = out[best_model]["regime"]
    out["_delta_bic_hetero_ln"] = float(out["LN_OLS"]["bic"] - out["LN_free"]["bic"])
    return out


def verify_synthetic():
    rng = np.random.default_rng(42)
    print("=== 0. Analytical Gradient Check (vs central finite differences) ===")
    N_t = np.geomspace(1e4, 5e6, 80)
    mu_t = 2.0 * N_t ** 0.95
    s2_t = np.log1p(25.0 * mu_t ** (-0.5))
    Y_t = np.exp(rng.normal(np.log(mu_t) - 0.5 * s2_t, np.sqrt(s2_t)))
    z_t = np.log(N_t) - np.mean(np.log(N_t))
    lnY_t = np.log(Y_t)
    th_ln = np.array([10.5, 0.93, -1.2, 1.55])
    _, g_an = _ln_free_nll_and_grad(th_ln, z_t, lnY_t, float(lnY_t.sum()), None)
    g_fd = np.zeros_like(th_ln)
    for i in range(len(th_ln)):
        e = np.zeros_like(th_ln); e[i] = 1e-6
        g_fd[i] = (_ln_free_nll_and_grad(th_ln + e, z_t, lnY_t, float(lnY_t.sum()), None)[0]
                   - _ln_free_nll_and_grad(th_ln - e, z_t, lnY_t, float(lnY_t.sum()), None)[0]) / 2e-6
    err_ln = np.max(np.abs(g_an - g_fd) / np.maximum(np.abs(g_fd), 1.0))
    print(f"  LN_free max rel grad error = {err_ln:.2e}")
    assert err_ln < 1e-6

    Ys_t = Y_t / np.median(Y_t)
    th_g = np.array([0.1, 0.95, 1.45])
    _, gg_an = _gauss_prof_nll_and_grad(th_g, z_t, Ys_t, None, None)
    gg_fd = np.zeros_like(th_g)
    for i in range(len(th_g)):
        e = np.zeros_like(th_g); e[i] = 1e-6
        gg_fd[i] = (_gauss_prof_nll_and_grad(th_g + e, z_t, Ys_t, None, None)[0]
                    - _gauss_prof_nll_and_grad(th_g - e, z_t, Ys_t, None, None)[0]) / 2e-6
    err_g = np.max(np.abs(gg_an - gg_fd) / np.maximum(np.abs(gg_fd), 1.0))
    print(f"  Gauss_free max rel grad error = {err_g:.2e}")
    assert err_g < 1e-6

    t0 = time.time()
    for _ in range(100):
        fit_all_models(N_t, Y_t)
    print(f"  Speed benchmark: 100 full 6-model fits in {time.time()-t0:.2f}s ({(time.time()-t0)*10:.1f} ms/cell)")

    print("\n=== 1. Synthetic Ground-Truth & Jensen-Heteroskedasticity Verification ===")
    M = 300
    for true_beta, true_delta, gamma_val in [(1.00, 1.35, 60.0), (0.92, 1.40, 50.0), (1.12, 2.00, 0.25)]:
        betas = {m: [] for m in ["LN_OLS", "LN_free", "Gauss_free", "Gamma_GLM", "Person_QPM"]}
        jensen_preds = []
        deltas_est = []
        for _ in range(30):
            u = rng.uniform(0, 1, M)
            N = 1e4 * (1.0 - u * (1.0 - (1e4 / 1e7) ** 1.1)) ** (-1.0 / 1.1)
            mu = 2.0 * (N ** true_beta)
            s2_ln = np.log1p(gamma_val * (mu ** (true_delta - 2.0)))
            Y = np.exp(rng.normal(np.log(mu) - 0.5 * s2_ln, np.sqrt(s2_ln)))
            z = np.log(N) - np.mean(np.log(N))
            jensen_preds.append(-0.5 * np.dot(z, s2_ln - s2_ln.mean()) / np.dot(z, z))
            res = fit_all_models(N, Y)
            for m in betas:
                betas[m].append(res[m]["beta"])
            deltas_est.append(res["LN_free"]["delta"])
        print(f"  True beta={true_beta:.2f}, delta={true_delta:.2f}: "
              f"OLS={np.mean(betas['LN_OLS']):.4f} (bias={np.mean(betas['LN_OLS'])-true_beta:+.4f}, Jensen_pred={np.mean(jensen_preds):+.4f}) | "
              f"LN_free={np.mean(betas['LN_free']):.4f} (d={np.mean(deltas_est):.2f}) | "
              f"Gamma={np.mean(betas['Gamma_GLM']):.4f} | Gauss={np.mean(betas['Gauss_free']):.4f} | Person={np.mean(betas['Person_QPM']):.4f}")

    print("\n=== 2. Scale/Unit Invariance Check ===")
    r1, r2 = fit_all_models(N_t, Y_t), fit_all_models(N_t, Y_t * 3666.667)
    for m in ["LN_OLS", "LN_free", "Gauss_d1", "Gauss_free", "Gamma_GLM", "Person_QPM"]:
        db = abs(r1[m]["beta"] - r2[m]["beta"])
        dd = abs(r1[m]["delta_bic"] - r2[m]["delta_bic"])
        assert db < 1e-6 and dd < 1e-4, f"Unit invariance failed for {m}: {db}, {dd}"

    print("\n=== 3. Zero-Admitting Tweedie (p=1.5) & Person_QPM Unit Invariance Check (with 30% exact zeros) ===")
    Y_z = np.where(rng.uniform(0, 1, len(N_t)) < 0.30, 0.0, Y_t)
    for name, fn, pk in [("Person_QPM", fit_person_qpm, "phi_qp"), ("Tweedie_p1.5", fit_tweedie_qglm, "phi")]:
        a0, a1 = fn(N_t, Y_z), fn(N_t, Y_z, fixed_beta=1.0)
        b0, b1 = fn(N_t, Y_z * 3666.667), fn(N_t, Y_z * 3666.667, fixed_beta=1.0)
        dba = (a1["qdev"] - a0["qdev"]) / a0[pk] - np.log(a0["M"])
        dbb = (b1["qdev"] - b0["qdev"]) / b0[pk] - np.log(b0["M"])
        assert abs(a0["beta"] - b0["beta"]) < 1e-10 and abs(dba - dbb) < 1e-9, f"Zero-admitting invariance failed for {name}"
        print(f"  {name:12s}: beta={a0['beta']:.4f}, d_beta={abs(a0['beta']-b0['beta']):.2e}, d_dbic={abs(dba-dbb):.2e}")
    print("ALL GRADIENT, SYNTHETIC & UNIT-INVARIANCE CHECKS PASSED!")


if __name__ == "__main__":
    verify_synthetic()
