#!/usr/bin/env python3
"""
Rigorous statistical analysis of first-plastic-event strain x1 datasets for PC-003905.
Tests:
  - Per-N summary with bootstrap CIs (mean, median, quantiles, MLE Weibull shape k = 1 + theta)
  - Running/local FSS exponents alpha(N1, N2) and theta_eff(N) = -1/alpha - 1
  - Joint EVT-Weibull MLE: x1 ~ Weibull(k = 1+theta, lam = A * N^{-1/(1+theta)})
    comparing theta=2/3, theta=1/2, free theta via log-lik, LRT, AIC, BIC, and held-out largest N
  - WLS power-law fit on ln<x1>, ln(median), ln(q10), ln(q90) with chi2/dof & p-value
  - Bin-free cumulative hazard collapse F_N(x) = -(1/N)*ln(S_N(x)) and crossover fit
    F(x) = a * x^(1+theta) + b * x^(1+theta2) (fixed theta=2/3 vs fixed theta=1/2 vs free)
  - KS / Anderson-Darling goodness of fit on collapsed Weibull shape
  - Two-sample comparison for step-size / tolerance convergence checks
"""
import argparse, glob, json, os, re, sys
import numpy as np
from scipy import optimize, stats, special


def load_file(path):
    meta = {}
    rows = []
    header = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                for m in re.finditer(r"([A-Za-z0-9_]+)=([^\s]+)", line):
                    k, v = m.group(1), m.group(2)
                    try:
                        meta[k] = float(v) if ('.' in v or 'e' in v.lower()) else int(v)
                    except ValueError:
                        meta[k] = v
                continue
            if header is None:
                header = line.split()
                continue
            parts = line.split()
            if len(parts) == len(header):
                rows.append([float(x) for x in parts])
    if not rows:
        return meta, None
    arr = np.array(rows, dtype=np.float64)
    data = {col: arr[:, i] for i, col in enumerate(header)}
    return meta, data


def weibull_loglik_fixed_k(x, k, lam):
    n = len(x)
    lk = np.log(k)
    ll = np.log(lam)
    y = x / lam
    return n * (lk - ll) + (k - 1.0) * np.sum(np.log(y)) - np.sum(y ** k)


def weibull_mle_1d(x):
    """Exact profile MLE for Weibull(k, lam) on positive sample x."""
    lx = np.log(x)
    def neg_prof_ll(k):
        if k <= 0.05 or k > 20.0:
            return 1e30
        yk = np.exp(k * lx)
        lam_k = np.mean(yk)
        n = len(x)
        return -(n * np.log(k) - n * np.log(lam_k) + (k - 1.0) * np.sum(lx) - n)

    res = optimize.minimize_scalar(neg_prof_ll, bounds=(0.2, 8.0), method="bounded", options={"xatol": 1e-10})
    k = res.x
    lam = float(np.mean(x ** k) ** (1.0 / k))
    ll = weibull_loglik_fixed_k(x, k, lam)
    # Fisher info SE on k for Weibull: Var(k_hat) approx (6/pi^2) * k^2 / n
    se_k = np.sqrt(6.0 / (np.pi ** 2)) * k / np.sqrt(len(x))
    return k, lam, ll, se_k


def weibull_mle_fixed_shape(x, k):
    lam = float(np.mean(x ** k) ** (1.0 / k))
    ll = weibull_loglik_fixed_k(x, k, lam)
    return lam, ll


def joint_evt_mle(Ns, xs_list, theta_fixed=None):
    """
    Joint MLE of x_1(N) ~ Weibull(k = 1 + theta, lam = A * N^{-1/(1+theta)})
    """
    all_lx = [np.log(x) for x in xs_list]
    all_lN = np.array([np.log(N) for N in Ns])
    ns = np.array([len(x) for x in xs_list], dtype=np.float64)
    ntot = float(np.sum(ns))

    def neg_ll_for_theta(theta):
        if theta <= -0.5 or theta > 5.0:
            return 1e30
        k = 1.0 + theta
        alpha = -1.0 / k
        # Optimal A^k = (1/ntot) * sum_i sum_j (x_{ij} * N_i^{-alpha})^k = (1/ntot) * sum_i N_i * sum_j x_{ij}^k
        s_xk = 0.0
        s_lx = 0.0
        for N, lx in zip(Ns, all_lx):
            s_xk += N * np.sum(np.exp(k * lx))
            s_lx += np.sum(lx)
        Ak = s_xk / ntot
        # ll = ntot*log(k) - ntot*log(Ak) + (k-1)*s_lx + sum_i n_i * log(N_i) - ntot
        ll = ntot * np.log(k) - ntot * np.log(Ak) + theta * s_lx + np.sum(ns * all_lN) - ntot
        return -ll

    if theta_fixed is not None:
        ll = -neg_ll_for_theta(theta_fixed)
        k = 1.0 + theta_fixed
        s_xk = sum(N * np.sum(x ** k) for N, x in zip(Ns, xs_list))
        A = float((s_xk / ntot) ** (1.0 / k))
        npar = 1
        return theta_fixed, A, ll, npar
    else:
        res = optimize.minimize_scalar(neg_ll_for_theta, bounds=(-0.1, 3.0), method="bounded", options={"xatol": 1e-10})
        theta = res.x
        ll = -res.fun
        k = 1.0 + theta
        s_xk = sum(N * np.sum(x ** k) for N, x in zip(Ns, xs_list))
        A = float((s_xk / ntot) ** (1.0 / k))
        # Numerical Hessian for SE on theta
        eps = 1e-4
        d2 = (neg_ll_for_theta(theta + eps) - 2.0 * neg_ll_for_theta(theta) + neg_ll_for_theta(theta - eps)) / (eps * eps)
        se_theta = float(1.0 / np.sqrt(max(d2, 1e-12)))
        return theta, A, ll, 2, se_theta


def joint_scale_free_mle(Ns, xs_list, theta_shape_fixed=None):
    """
    Allow free scale lam_N at each N, sharing a single Weibull shape k = 1+theta.
    Tests Weibull shape independently of the FSS power law.
    """
    ntot = sum(len(x) for x in xs_list)
    def neg_ll(theta):
        if theta <= -0.5 or theta > 5.0:
            return 1e30
        k = 1.0 + theta
        ll = 0.0
        for x in xs_list:
            _, lli = weibull_mle_fixed_shape(x, k)
            ll += lli
        return -ll

    if theta_shape_fixed is not None:
        return theta_shape_fixed, -neg_ll(theta_shape_fixed)
    res = optimize.minimize_scalar(neg_ll, bounds=(-0.1, 3.0), method="bounded", options={"xatol": 1e-10})
    eps = 1e-4
    d2 = (neg_ll(res.x + eps) - 2.0 * neg_ll(res.x) + neg_ll(res.x - eps)) / (eps * eps)
    se = float(1.0 / np.sqrt(max(d2, 1e-12)))
    return float(res.x), float(-res.fun), se


def _profile_ci95(neg_ll, th_hat, ll_max, lo_bound=-0.90, hi_bound=5.0):
    """Exact 95% profile-likelihood CI where 2*(ll_max - ll(th)) <= chi2_{1,0.95}."""
    target = ll_max - 0.5 * float(stats.chi2.ppf(0.95, 1))
    def f(t):
        return -neg_ll(t) - target
    lo = float(lo_bound)
    if f(lo) < 0.0 and lo < th_hat:
        lo = float(optimize.brentq(f, lo, th_hat, xtol=1e-8))
    hi = float(hi_bound)
    if f(hi) < 0.0 and hi > th_hat:
        hi = float(optimize.brentq(f, th_hat, hi, xtol=1e-8))
    return [lo, hi]


def rc_weibull_shape_quantile(xs_list, q, rmode="ceil", compute_ci=True, marginal=False):
    """
    Type-II right-censored pooled Weibull MLE keeping the lowest fraction q of
    thresholds at each N (with free scale lam_N per N and shared shape k = 1+theta).
    At each N, the r_N smallest observations x_(1) <= ... <= x_(r_N) are observed
    and the remaining M_N - r_N observations are right-censored at x_c = x_(r_N).
    For q >= 1.0 and marginal=False, reduces identically to joint_scale_free_mle.
    When marginal=True, maximizes the exact scale-invariant marginal (REML) log-likelihood
      ell_marg(k) = sum_g ell_{p,g}(k) - G * ln(k)
    obtained by integrating out the G nuisance scales lam_g under the Haar measure dlam_g/lam_g,
    which removes the O(G/R) Neyman-Scott incidental-parameter bias.
    """
    cuts = []
    for x in xs_list:
        xs = np.sort(x)
        n = len(xs)
        if q >= 1.0:
            r = n
        elif rmode == "ceil":
            r = max(1, int(np.ceil(q * n)))
        elif rmode == "floor":
            r = max(1, int(np.floor(q * n)))
        elif rmode == "round":
            r = max(1, int(round(q * n)))
        else:
            raise ValueError(f"Unknown rmode: {rmode}")
        cuts.append((xs[:r], float(xs[r - 1]), r, n - r))
    G = len(cuts)

    def neg_ll(theta):
        k = 1.0 + theta
        if k <= 0.05 or k > 15.0:
            return 1e30
        ll = 0.0
        for xin, xc, nin, nout in cuts:
            S = np.sum(xin ** k) + nout * (xc ** k)
            lamk = S / nin
            ll += nin * np.log(k) - nin * np.log(lamk) + (k - 1.0) * np.sum(np.log(xin)) - nin
        if marginal:
            ll -= G * np.log(k)
        return -ll

    res = optimize.minimize_scalar(neg_ll, bounds=(-0.6, 5.0), method="bounded", options={"xatol": 1e-10})
    eps = 1e-4
    d2 = (neg_ll(res.x + eps) - 2.0 * neg_ll(res.x) + neg_ll(res.x - eps)) / (eps * eps)
    se = float(1.0 / np.sqrt(max(d2, 1e-12)))
    ll_f = float(-res.fun)
    ll_23 = float(-neg_ll(2.0 / 3.0))
    ll_12 = float(-neg_ll(0.5))
    lrt_23 = max(2.0 * (ll_f - ll_23), 0.0)
    lrt_12 = max(2.0 * (ll_f - ll_12), 0.0)
    out = {
        "q": float(q),
        "rmode": rmode,
        "marginal": bool(marginal),
        "n_in": int(sum(c[2] for c in cuts)),
        "n_tot": int(sum(c[2] + c[3] for c in cuts)),
        "theta": float(res.x),
        "se": se,
        "ll_free": ll_f,
        "lrt_23": float(lrt_23),
        "p_23": float(stats.chi2.sf(lrt_23, 1)),
        "lrt_12": float(lrt_12),
        "p_12": float(stats.chi2.sf(lrt_12, 1)),
    }
    if compute_ci:
        out["pl_ci95"] = _profile_ci95(neg_ll, float(res.x), ll_f)
    return out


def rc_weibull_joint_quantile(Ns, xs_list, q, rmode="ceil", compute_ci=True):
    """
    Type-II right-censored joint EVT-Weibull MLE (lam_N = A * N^{-1/(1+theta)})
    keeping the lowest fraction q of thresholds at each N.
    """
    cuts = []
    for N, x in zip(Ns, xs_list):
        xs = np.sort(x)
        n = len(xs)
        if q >= 1.0:
            r = n
        elif rmode == "ceil":
            r = max(1, int(np.ceil(q * n)))
        elif rmode == "floor":
            r = max(1, int(np.floor(q * n)))
        else:
            r = max(1, int(round(q * n)))
        cuts.append((float(N), xs[:r], float(xs[r - 1]), r, n - r))
    nin_tot = int(sum(c[3] for c in cuts))
    ntot = int(sum(c[3] + c[4] for c in cuts))

    def neg_ll(theta):
        k = 1.0 + theta
        if k <= 0.05 or k > 15.0:
            return 1e30
        denom = sum(N * (np.sum(xin ** k) + nout * (xc ** k)) for N, xin, xc, nin, nout in cuts)
        a_opt = nin_tot / denom
        ll = (
            nin_tot * np.log(a_opt * k)
            + sum(nin * np.log(N) + (k - 1.0) * np.sum(np.log(xin)) for N, xin, xc, nin, nout in cuts)
            - nin_tot
        )
        return -ll

    res = optimize.minimize_scalar(neg_ll, bounds=(-0.6, 5.0), method="bounded", options={"xatol": 1e-10})
    eps = 1e-4
    d2 = (neg_ll(res.x + eps) - 2.0 * neg_ll(res.x) + neg_ll(res.x - eps)) / (eps * eps)
    se = float(1.0 / np.sqrt(max(d2, 1e-12)))
    ll_f = float(-res.fun)
    lrt_23 = max(2.0 * (ll_f - (-neg_ll(2.0 / 3.0))), 0.0)
    lrt_12 = max(2.0 * (ll_f - (-neg_ll(0.5))), 0.0)
    out = {
        "q": float(q),
        "rmode": rmode,
        "n_in": nin_tot,
        "n_tot": ntot,
        "theta": float(res.x),
        "se": se,
        "lrt_23": float(lrt_23),
        "p_23": float(stats.chi2.sf(lrt_23, 1)),
        "lrt_12": float(lrt_12),
        "p_12": float(stats.chi2.sf(lrt_12, 1)),
    }
    if compute_ci:
        out["pl_ci95"] = _profile_ci95(neg_ll, float(res.x), ll_f)
    return out


def rc_weibull_fixed_x(Ns, xs_list, xc, free_scale=False, compute_ci=True):
    """
    Type-I right-censored Weibull MLE on x <= xc across sizes Ns.
    If free_scale=False, fits joint EVT hazard F(x) = a * x^(1+theta).
    If free_scale=True, allows a separate scale lam_N at each N with n_in(N) > 0.
    """
    if not free_scale:
        all_N = np.concatenate([np.full(len(x), float(N)) for N, x in zip(Ns, xs_list)])
        all_x = np.concatenate(xs_list)
        m = all_x <= xc
        n_in = int(np.sum(m))
        if n_in < 10:
            return None
        xin = all_x[m]; Nin = all_N[m]; Nout = all_N[~m]
        lxin = np.log(xin)
        def neg_ll(theta):
            k = 1.0 + theta
            if k <= 0.05 or k > 15.0:
                return 1e30
            denom = np.sum(Nin * (xin ** k)) + np.sum(Nout) * (xc ** k)
            a_opt = n_in / denom
            return -(n_in * np.log(a_opt * k) + np.sum(np.log(Nin)) + (k - 1.0) * np.sum(lxin) - n_in)
        n_tot = int(len(all_x))
    else:
        cuts = []
        for x in xs_list:
            m = x <= xc
            nin = int(np.sum(m))
            if nin > 0:
                cuts.append((x[m], nin, len(x) - nin))
        n_in = int(sum(c[1] for c in cuts))
        n_tot = int(sum(len(x) for x in xs_list))
        if n_in < 10:
            return None
        def neg_ll(theta):
            k = 1.0 + theta
            if k <= 0.05 or k > 15.0:
                return 1e30
            ll = 0.0
            for xin, nin, nout in cuts:
                S = np.sum(xin ** k) + nout * (xc ** k)
                lamk = S / nin
                ll += nin * np.log(k) - nin * np.log(lamk) + (k - 1.0) * np.sum(np.log(xin)) - nin
            return -ll

    res = optimize.minimize_scalar(neg_ll, bounds=(-0.6, 5.0), method="bounded", options={"xatol": 1e-10})
    eps = 1e-4
    d2 = (neg_ll(res.x + eps) - 2.0 * neg_ll(res.x) + neg_ll(res.x - eps)) / (eps * eps)
    se = float(1.0 / np.sqrt(max(d2, 1e-12)))
    ll_f = float(-res.fun)
    lrt_13 = max(2.0 * (ll_f - (-neg_ll(1.0 / 3.0))), 0.0)
    lrt_12 = max(2.0 * (ll_f - (-neg_ll(0.5))), 0.0)
    lrt_23 = max(2.0 * (ll_f - (-neg_ll(2.0 / 3.0))), 0.0)
    out = {
        "xc": float(xc),
        "n_in": n_in,
        "n_tot": n_tot,
        "theta": float(res.x),
        "se": se,
        "two_dLL_13": float(lrt_13),
        "two_dLL_12": float(lrt_12),
        "two_dLL_23": float(lrt_23),
        "p_13": float(stats.chi2.sf(lrt_13, 1)),
        "p_12": float(stats.chi2.sf(lrt_12, 1)),
        "p_23": float(stats.chi2.sf(lrt_23, 1)),
    }
    if compute_ci:
        out["pl_ci95"] = _profile_ci95(neg_ll, float(res.x), ll_f)
    return out


def burr_xii_shape_mle(xs_list):
    """
    Gamma-mixed Weibull (Burr-XII) pooled MLE with shared small-x shape k=1+theta,
    shared overdispersion parameter nu>0 (sample-to-sample rate CV = 1/sqrt(nu)),
    and free scale lam_N per N:
      S_N(x) = [1 + (x / lam_N)^k / nu]^{-nu}.
    Reduces identically to pure Weibull(k, lam_N) as nu -> infinity.
    """
    weib = rc_weibull_shape_quantile(xs_list, 1.0, compute_ci=False)
    ll_weib = weib["ll_free"]
    ntot = int(sum(len(x) for x in xs_list))

    def profile_nll(params):
        th, lnu = params
        k = 1.0 + th
        if k <= 0.1 or k > 6.0 or lnu < -2.0 or lnu > 10.0:
            return 1e30
        nu = float(np.exp(lnu))
        ll = 0.0
        for x in xs_list:
            n = len(x)
            xk = x ** k
            lx = np.log(x)
            c0 = 1.0 / (nu * float(np.mean(xk)))
            def score_lc(lc):
                c = float(np.exp(lc))
                z = c * xk
                return float(np.sum(z / (1.0 + z))) - n / (nu + 1.0)
            lo = float(np.log(c0)) - 10.0
            hi = float(np.log(c0)) + 10.0
            while score_lc(lo) > 0.0 and lo > -60.0:
                lo -= 10.0
            while score_lc(hi) < 0.0 and hi < 60.0:
                hi += 10.0
            if score_lc(lo) * score_lc(hi) > 0.0:
                return 1e30
            lc_opt = optimize.brentq(score_lc, lo, hi, xtol=1e-10)
            c_opt = float(np.exp(lc_opt))
            ll += (
                n * np.log(nu * k) + n * lc_opt
                + (k - 1.0) * float(np.sum(lx))
                - (nu + 1.0) * float(np.sum(np.log1p(c_opt * xk)))
            )
        return -ll

    best = None
    for th0 in [0.3, 0.5, 0.7]:
        for lnu0 in [0.5, 1.5, 3.0, 5.0]:
            res = optimize.minimize(
                profile_nll, [th0, lnu0], method="Nelder-Mead",
                options={"maxiter": 2000, "xatol": 1e-6, "fatol": 1e-6},
            )
            if best is None or res.fun < best.fun:
                best = res
    th_b, lnu_b = float(best.x[0]), float(best.x[1])
    ll_b = float(-best.fun)
    nu_b = float(np.exp(lnu_b))
    two_dll = max(2.0 * (ll_b - ll_weib), 0.0)
    dbic = float(np.log(ntot)) - two_dll
    r23 = optimize.minimize_scalar(lambda lnu: profile_nll([2.0 / 3.0, lnu]), bounds=(-1.0, 9.0), method="bounded")
    r12 = optimize.minimize_scalar(lambda lnu: profile_nll([0.5, lnu]), bounds=(-1.0, 9.0), method="bounded")
    ll_23 = float(-r23.fun)
    ll_12 = float(-r12.fun)
    return {
        "ntot": ntot,
        "weib_theta": float(weib["theta"]),
        "weib_ll": float(ll_weib),
        "burr_theta": th_b,
        "burr_nu": nu_b,
        "burr_cv": float(1.0 / np.sqrt(nu_b)),
        "burr_ll": ll_b,
        "two_dLL_vs_weib": float(two_dll),
        "p_vs_weib": float(stats.chi2.sf(two_dll, 1)),
        "dBIC_vs_weib": float(dbic),
        "p_23": float(stats.chi2.sf(max(2.0 * (ll_b - ll_23), 0.0), 1)),
        "p_12": float(stats.chi2.sf(max(2.0 * (ll_b - ll_12), 0.0), 1)),
    }


def left_trunc_shape_mle(xs_list, x0_list):
    """
    Left-truncated pooled Weibull shape MLE on x > x0_N with free scale lam_N per N.
    Used to verify absence of bottom-edge step-size resolution bias near h_min.
    """
    n_drop = 0
    kept = []
    for x, x0 in zip(xs_list, x0_list):
        xt = x[x > x0]
        n_drop += int(len(x) - len(xt))
        if len(xt) > 0:
            kept.append((xt, float(x0)))

    def neg_ll(theta):
        k = 1.0 + theta
        if k <= 0.05 or k > 15.0:
            return 1e30
        ll = 0.0
        for xt, x0 in kept:
            m = len(xt)
            S = np.sum(xt ** k - x0 ** k)
            if S <= 0:
                return 1e30
            lamk = S / m
            ll += m * np.log(k) - m * np.log(lamk) + (k - 1.0) * np.sum(np.log(xt)) - m
        return -ll

    res = optimize.minimize_scalar(neg_ll, bounds=(-0.5, 4.0), method="bounded", options={"xatol": 1e-10})
    return float(res.x), int(n_drop)


def pooled_hill_tail(xs_list, q):
    """Model-free, scale-invariant pooled Hill / truncated-Pareto lower-tail estimator.
    Under pure power law p(x) ~ x^theta for x <= u_g = x_{g,(r_g+1)},
    Z_{g,i} = -ln(x_{g,(i)} / u_g) ~ i.i.d. Exp(rate k=1+theta), so 2*k*S ~ chi2(2*R).
    Also returns the exact Weibull-truncation-adjusted estimate at quantile q.
    """
    from scipy import integrate
    S = 0.0
    R = 0
    for x in xs_list:
        xs = np.sort(np.asarray(x, dtype=np.float64))
        M = len(xs)
        r = max(1, min(int(np.ceil(q * M)), M - 1))
        u = xs[r]
        S += float(np.sum(np.log(u / xs[:r])))
        R += r
    k_mle = R / S
    k_unb = (R - 1) / S
    se_k = k_unb / np.sqrt(max(R - 2, 1))
    lo_k = float(stats.chi2.ppf(0.025, 2 * R) / (2.0 * S))
    hi_k = float(stats.chi2.ppf(0.975, 2 * R) / (2.0 * S))

    def _exact_p(k0):
        cdf = float(stats.chi2.cdf(2.0 * k0 * S, 2 * R))
        return 2.0 * min(cdf, 1.0 - cdf)

    a = -np.log(max(1.0 - q, 1e-12))
    num, _ = integrate.quad(lambda t: (-np.log(t)) * np.exp(-a * t), 0.0, 1.0)
    c_weib = float(num / ((1.0 - np.exp(-a)) / a))
    return {
        "q": float(q), "R": int(R),
        "theta_mle": float(k_mle - 1.0), "theta_unb": float(k_unb - 1.0), "se": float(se_k),
        "ci95": [float(lo_k - 1.0), float(hi_k - 1.0)],
        "p_23_pareto": _exact_p(5.0 / 3.0), "p_12_pareto": _exact_p(1.5),
        "c_weib": c_weib,
        "theta_weib_corr": float(k_unb * c_weib - 1.0),
        "ci95_weib_corr": [float(lo_k * c_weib - 1.0), float(hi_k * c_weib - 1.0)],
        "p_23_weib_corr": _exact_p((5.0 / 3.0) / c_weib),
    }


def crossover_evt_mle(Ns, xs_list, theta_fixed=None, theta2_fixed=None):
    """
    Two-term cumulative hazard (generalizing Lerner et al. 2018 Eq. 5):
      F(x) = a * x^(1 + theta) + b * x^(1 + theta2),  a >= 0, b >= 0
      S_N(x) = exp(-N * F(x)),  p_N(x) = N * F'(x) * exp(-N * F(x))
    """
    all_N = np.concatenate([np.full(len(x), float(N)) for N, x in zip(Ns, xs_list)])
    all_x = np.concatenate(xs_list)
    all_lx = np.log(all_x)

    def neg_ll(params):
        idx = 0
        la = params[idx]; idx += 1
        lb = params[idx]; idx += 1
        if theta_fixed is None:
            th = params[idx]; idx += 1
        else:
            th = theta_fixed
        if theta2_fixed is None:
            th2 = params[idx]; idx += 1
        else:
            th2 = theta2_fixed
        if th <= -0.2 or th > 3.0 or th2 <= th + 0.05 or th2 > 10.0:
            return 1e30
        if la < -30 or la > 30 or lb < -30 or lb > 30:
            return 1e30
        a = np.exp(la)
        b = np.exp(lb)
        k1 = 1.0 + th
        k2 = 1.0 + th2
        t1 = a * np.exp(k1 * all_lx)
        t2 = b * np.exp(k2 * all_lx)
        F = t1 + t2
        fp = (k1 * t1 + k2 * t2) / all_x
        if np.any(fp <= 0) or not np.all(np.isfinite(F)):
            return 1e30
        ll = np.sum(np.log(all_N * fp) - all_N * F)
        if not np.isfinite(ll):
            return 1e30
        return -ll

    # Init from single power-law scale
    th0 = 2.0/3.0 if theta_fixed is None else theta_fixed
    k0 = 1.0 + th0
    A0 = np.median(all_x * (all_N ** (1.0 / k0)))
    a0 = float((1.0 / A0) ** k0)
    x0 = [np.log(max(a0 * 0.8, 1e-12)), np.log(max(a0 * 0.2, 1e-12))]
    if theta_fixed is None:
        x0.append(0.6)
    if theta2_fixed is None:
        x0.append(2.5)
    best = None
    for bfac in [1e-3, 1e-1, 1.0, 10.0, 100.0]:
        xi = list(x0)
        xi[1] = x0[0] + np.log(bfac)
        res = optimize.minimize(neg_ll, xi, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-7, "fatol": 1e-7})
        if best is None or res.fun < best.fun:
            best = res
    npar = len(x0)
    return best, -best.fun, npar


def wls_powerlaw(Ns, ys, ses):
    """Weighted least squares fit ln(y) = c + alpha * ln(N)."""
    x = np.log(np.array(Ns, dtype=np.float64))
    y = np.log(np.array(ys, dtype=np.float64))
    s = np.array(ses, dtype=np.float64)
    w = 1.0 / (s * s)
    S = np.sum(w); Sx = np.sum(w * x); Sy = np.sum(w * y)
    Sxx = np.sum(w * x * x); Sxy = np.sum(w * x * y)
    det = S * Sxx - Sx * Sx
    alpha = (S * Sxy - Sx * Sy) / det
    c = (Sxx * Sy - Sx * Sxy) / det
    se_alpha = np.sqrt(S / det)
    chi2 = float(np.sum(w * (y - (c + alpha * x)) ** 2))
    dof = len(Ns) - 2
    pval = float(stats.chi2.sf(chi2, dof)) if dof > 0 else np.nan
    return alpha, se_alpha, c, chi2, dof, pval


def bootstrap_stats(x, rng, nboot=1000):
    n = len(x)
    idx = rng.integers(0, n, size=(nboot, n))
    xb = x[idx]
    means = np.mean(xb, axis=1)
    meds = np.median(xb, axis=1)
    q10 = np.quantile(xb, 0.10, axis=1)
    q90 = np.quantile(xb, 0.90, axis=1)
    return {
        "se_ln_mean": float(np.std(np.log(means))),
        "se_ln_med": float(np.std(np.log(meds))),
        "se_ln_q10": float(np.std(np.log(q10))),
        "se_ln_q90": float(np.std(np.log(q90))),
    }


def analyze_group(label, files, fit_max_N=None, out_json=None):
    rng = np.random.default_rng(12345)
    by_N = {}
    for f in sorted(files):
        meta, data = load_file(f)
        if data is None:
            continue
        N = int(meta["N"])
        if N not in by_N:
            by_N[N] = {"meta": meta, "data": {k: [] for k in data}}
        for k, v in data.items():
            by_N[N]["data"][k].append(v)

    Ns = sorted(by_N.keys())
    if not Ns:
        print(f"No data for {label}")
        return None

    print(f"\n==================== {label} ====================")
    print(f"{'N':>6} {'M':>5} {'fnd':>5} {'irr0':>5} {'<e_is>':>8} {'<x1>':>11} {'med':>11} {'q10':>11} {'q90':>11} {'k_MLE':>7} {'se_k':>6} {'th_k':>7} {'KS_p':>6} {'KS23_p':>7} {'KS12_p':>7} {'<PR*N>':>7}")
    stats_per_N = {}
    xs_by_N = {}
    for N in Ns:
        d = {k: np.concatenate(v) for k, v in by_N[N]["data"].items()}
        found = d["found"] == 1
        x = d["x1"][found]
        # Exclude exact zero glitches if any
        x = x[x > 0]
        xs_by_N[N] = x
        fnd_frac = float(np.mean(found))
        irr0_frac = float(np.mean(d["irrev0_dr"][found] > 1e-4))
        bs = bootstrap_stats(x, rng, nboot=1000)
        k, lam, ll, se_k = weibull_mle_1d(x)
        lam23, ll23 = weibull_mle_fixed_shape(x, 5.0/3.0)
        lam12, ll12 = weibull_mle_fixed_shape(x, 1.5)
        ks_free = stats.kstest(x, "weibull_min", args=(k, 0.0, lam))
        ks23 = stats.kstest(x, "weibull_min", args=(5.0/3.0, 0.0, lam23))
        ks12 = stats.kstest(x, "weibull_min", args=(1.5, 0.0, lam12))
        st = {
            "N": N, "M": int(len(x)), "found_frac": fnd_frac, "irrev0_frac": irr0_frac,
            "e_is": float(np.mean(d["e_is"])), "press": float(np.mean(d["press"])),
            "sig0_std": float(np.std(d["sig0"])),
            "mean": float(np.mean(x)), "median": float(np.median(x)),
            "q05": float(np.quantile(x, 0.05)), "q10": float(np.quantile(x, 0.10)),
            "q25": float(np.quantile(x, 0.25)), "q75": float(np.quantile(x, 0.75)),
            "q90": float(np.quantile(x, 0.90)), "q95": float(np.quantile(x, 0.95)),
            "k_mle": float(k), "lam_mle": float(lam), "se_k": float(se_k),
            "theta_shape": float(k - 1.0),
            "ll_free": float(ll), "ll_23": float(ll23), "ll_12": float(ll12),
            "ks_free_p": float(ks_free.pvalue), "ks_23_p": float(ks23.pvalue), "ks_12_p": float(ks12.pvalue),
            "pr_inv_med": float(np.median(d["pr_inv"][found])),
            "dU_drop_med": float(np.median(d["dU_drop"][found])),
            "bw_rel_max": float(np.max(d["bw"][found] / np.maximum(d["x1"][found], 1e-30))),
            **bs,
        }
        stats_per_N[N] = st
        print(f"{N:6d} {st['M']:5d} {fnd_frac:5.3f} {irr0_frac:5.3f} {st['e_is']:8.5f} "
              f"{st['mean']:11.4e} {st['median']:11.4e} {st['q10']:11.4e} {st['q90']:11.4e} "
              f"{k:7.3f} {se_k:6.3f} {k-1:7.3f} {ks_free.pvalue:6.3f} {ks23.pvalue:7.4f} {ks12.pvalue:7.4f} {st['pr_inv_med']:7.1f}")

    # Running local exponents between consecutive N
    print("\n  Running local exponents alpha = d(ln q)/d(ln N) and theta_eff = -1/alpha - 1:")
    running = []
    for i in range(len(Ns) - 1):
        N1, N2 = Ns[i], Ns[i + 1]
        s1, s2 = stats_per_N[N1], stats_per_N[N2]
        dlN = np.log(N2 / N1)
        a_mean = np.log(s2["mean"] / s1["mean"]) / dlN
        se_am = np.hypot(s1["se_ln_mean"], s2["se_ln_mean"]) / dlN
        a_med = np.log(s2["median"] / s1["median"]) / dlN
        se_amed = np.hypot(s1["se_ln_med"], s2["se_ln_med"]) / dlN
        a_q10 = np.log(s2["q10"] / s1["q10"]) / dlN
        se_aq10 = np.hypot(s1["se_ln_q10"], s2["se_ln_q10"]) / dlN
        a_q90 = np.log(s2["q90"] / s1["q90"]) / dlN
        th_m = -1.0 / a_mean - 1.0
        print(f"    [{N1:5d} -> {N2:5d}]: alpha_mean={a_mean:+.4f}+/-{se_am:.4f} (th={th_m:.3f}) | "
              f"med={a_med:+.4f}+/-{se_amed:.4f} | q10={a_q10:+.4f}+/-{se_aq10:.4f} | q90={a_q90:+.4f}")
        running.append({"N1": N1, "N2": N2, "a_mean": float(a_mean), "se_a_mean": float(se_am),
                        "a_med": float(a_med), "a_q10": float(a_q10), "a_q90": float(a_q90)})

    # Fit subsets: full range, drop largest N (held-out), and upper-half N
    fit_sets = []
    if fit_max_N is not None:
        fit_Ns = [N for N in Ns if N <= fit_max_N]
        hold_Ns = [N for N in Ns if N > fit_max_N]
        fit_sets.append(("main_fit", fit_Ns, hold_Ns))
    else:
        fit_sets.append(("all_N", Ns, []))
        if len(Ns) >= 4:
            fit_sets.append(("drop_largest", Ns[:-1], [Ns[-1]]))
        if len(Ns) >= 5:
            fit_sets.append(("upper_N_ge_" + str(Ns[2]), Ns[2:], []))
        if len(Ns) >= 6:
            fit_sets.append(("upper_N_ge_" + str(Ns[3]), Ns[3:], []))

    summary = {"label": label, "per_N": stats_per_N, "running": running, "fits": {}}
    for fname, fNs, hNs in fit_sets:
        xs = [xs_by_N[N] for N in fNs]
        ntot = sum(len(x) for x in xs)
        print(f"\n  --- Fit set: {fname}  N={fNs}  held-out={hNs}  (M_tot={ntot}) ---")
        # WLS on mean, med, q10, q90
        for qname, key, sekey in [("mean", "mean", "se_ln_mean"),
                                  ("median", "median", "se_ln_med"),
                                  ("q10", "q10", "se_ln_q10"),
                                  ("q90", "q90", "se_ln_q90")]:
            a, sea, c, chi2, dof, pval = wls_powerlaw(fNs, [stats_per_N[N][key] for N in fNs],
                                                      [stats_per_N[N][sekey] for N in fNs])
            th = -1.0 / a - 1.0
            se_th = sea / (a * a)
            z23 = (a - (-0.6)) / sea
            z12 = (a - (-2.0/3.0)) / sea
            print(f"    WLS {qname:6s}: alpha={a:+.5f}+/-{sea:.5f} (theta={th:.4f}+/-{se_th:.4f}) "
                  f"chi2/dof={chi2:.2f}/{dof} p={pval:.4f} | z(2/3)={z23:+.2f} z(1/2)={z12:+.2f}")

        # Joint EVT-Weibull MLE
        th_f, A_f, ll_f, np_f, se_th_f = joint_evt_mle(fNs, xs, theta_fixed=None)
        th_23, A_23, ll_23, np_23 = joint_evt_mle(fNs, xs, theta_fixed=2.0/3.0)
        th_12, A_12, ll_12, np_12 = joint_evt_mle(fNs, xs, theta_fixed=0.5)
        aic_f = 2*np_f - 2*ll_f; bic_f = np_f*np.log(ntot) - 2*ll_f
        aic_23 = 2*np_23 - 2*ll_23; bic_23 = np_23*np.log(ntot) - 2*ll_23
        aic_12 = 2*np_12 - 2*ll_12; bic_12 = np_12*np.log(ntot) - 2*ll_12
        lrt_23 = 2*(ll_f - ll_23); p_23 = float(stats.chi2.sf(lrt_23, 1))
        lrt_12 = 2*(ll_f - ll_12); p_12 = float(stats.chi2.sf(lrt_12, 1))
        print(f"    Joint EVT-Weibull MLE:")
        print(f"      free     : theta={th_f:.5f}+/-{se_th_f:.5f} (alpha={-1/(1+th_f):.5f}, k={1+th_f:.5f}) A={A_f:.5f} ll={ll_f:.2f} AIC={aic_f:.2f} BIC={bic_f:.2f}")
        print(f"      theta=2/3: A={A_23:.5f} ll={ll_23:.2f} dAIC={aic_23-aic_f:+.2f} dBIC={bic_23-bic_f:+.2f} LRT={lrt_23:.2f} p={p_23:.4g}")
        print(f"      theta=1/2: A={A_12:.5f} ll={ll_12:.2f} dAIC={aic_12-aic_f:+.2f} dBIC={bic_12-bic_f:+.2f} LRT={lrt_12:.2f} p={p_12:.4g}")
        print(f"      ll(2/3)-ll(1/2) = {ll_23-ll_12:+.2f}  (dBIC_12_vs_23 = {bic_12-bic_23:+.2f})")

        # Shape-only pooled MLE (independent of FSS!)
        ths_f, lls_f, se_ths = joint_scale_free_mle(fNs, xs, None)
        _, lls_23 = joint_scale_free_mle(fNs, xs, 2.0/3.0)
        _, lls_12 = joint_scale_free_mle(fNs, xs, 0.5)
        print(f"    Shape-only pooled MLE (free lam_N):")
        print(f"      theta_shape={ths_f:.5f}+/-{se_ths:.5f} | 2*dLL(2/3)={2*(lls_f-lls_23):.2f} (p={stats.chi2.sf(2*(lls_f-lls_23),1):.4g}) | 2*dLL(1/2)={2*(lls_f-lls_12):.2f} (p={stats.chi2.sf(2*(lls_f-lls_12),1):.4g})")

        # Check collapsed KS test across all fNs
        y_f = np.concatenate([xs_by_N[N] / (A_f * (N ** (-1.0/(1.0+th_f)))) for N in fNs])
        y_23 = np.concatenate([xs_by_N[N] / (A_23 * (N ** (-0.6))) for N in fNs])
        y_12 = np.concatenate([xs_by_N[N] / (A_12 * (N ** (-2.0/3.0))) for N in fNs])
        ks_cf = stats.kstest(y_f, "weibull_min", args=(1.0 + th_f, 0.0, 1.0))
        ks_c23 = stats.kstest(y_23, "weibull_min", args=(5.0/3.0, 0.0, 1.0))
        ks_c12 = stats.kstest(y_12, "weibull_min", args=(1.5, 0.0, 1.0))
        print(f"    Collapsed KS: free D={ks_cf.statistic:.4f} p={ks_cf.pvalue:.4g} | 2/3 D={ks_c23.statistic:.4f} p={ks_c23.pvalue:.4g} | 1/2 D={ks_c12.statistic:.4f} p={ks_c12.pvalue:.4g}")

        # Held-out predictions
        hold_info = {}
        for hN in hNs:
            xh = xs_by_N[hN]
            mh = float(np.mean(xh)); seh = float(np.std(xh, ddof=1) / np.sqrt(len(xh)))
            pf = A_f * (hN ** (-1.0/(1.0+th_f))) * special.gamma(1.0 + 1.0/(1.0+th_f))
            p23 = A_23 * (hN ** (-0.6)) * special.gamma(1.6)
            p12 = A_12 * (hN ** (-2.0/3.0)) * special.gamma(1.0 + 2.0/3.0)
            llh_f = weibull_loglik_fixed_k(xh, 1.0+th_f, A_f * (hN ** (-1.0/(1.0+th_f))))
            llh_23 = weibull_loglik_fixed_k(xh, 5.0/3.0, A_23 * (hN ** (-0.6)))
            llh_12 = weibull_loglik_fixed_k(xh, 1.5, A_12 * (hN ** (-2.0/3.0)))
            print(f"    Held-out N={hN} (M={len(xh)}): obs <x1>={mh:.5e}+/-{seh:.2e} | pred free={pf:.5e} (z={(mh-pf)/seh:+.2f}) | 2/3={p23:.5e} (z={(mh-p23)/seh:+.2f}) | 1/2={p12:.5e} (z={(mh-p12)/seh:+.2f}) | OOS dLL(2/3-1/2)={llh_23-llh_12:+.2f}")
            hold_info[str(hN)] = {"obs_mean": mh, "se_mean": seh, "pred_free": pf, "pred_23": p23, "pred_12": p12,
                                  "ll_free": llh_f, "ll_23": llh_23, "ll_12": llh_12}

        # Crossover EVT fit (only on all_N or main_fit to avoid tiny sets)
        cx_info = {}
        if fname in ("all_N", "main_fit") and len(fNs) >= 5:
            b_f, llx_f, npx_f = crossover_evt_mle(fNs, xs, None, None)
            b_23, llx_23, npx_23 = crossover_evt_mle(fNs, xs, 2.0/3.0, None)
            b_12, llx_12, npx_12 = crossover_evt_mle(fNs, xs, 0.5, None)
            bicx_f = npx_f*np.log(ntot) - 2*llx_f
            bicx_23 = npx_23*np.log(ntot) - 2*llx_23
            bicx_12 = npx_12*np.log(ntot) - 2*llx_12
            print(f"    Crossover hazard F(x)=a*x^(1+th)+b*x^(1+th2):")
            print(f"      free     : th={b_f.x[2]:.4f} th2={b_f.x[3]:.3f} ll={llx_f:.2f} dBIC_vs_pure={bicx_f-bic_f:+.2f}")
            print(f"      theta=2/3: th2={b_23.x[2]:.3f} a={np.exp(b_23.x[0]):.4g} b={np.exp(b_23.x[1]):.4g} ll={llx_23:.2f} dBIC_vs_pure23={bicx_23-bic_23:+.2f} dBIC_vs_cxfree={bicx_23-bicx_f:+.2f}")
            print(f"      theta=1/2: th2={b_12.x[2]:.3f} a={np.exp(b_12.x[0]):.4g} b={np.exp(b_12.x[1]):.4g} ll={llx_12:.2f} dBIC_vs_pure12={bicx_12-bic_12:+.2f} dBIC_vs_cxfree={bicx_12-bicx_f:+.2f}")
            print(f"      crossover ll(2/3)-ll(1/2) = {llx_23-llx_12:+.2f}")
            cx_info = {
                "free": {"th": float(b_f.x[2]), "th2": float(b_f.x[3]), "ll": float(llx_f), "bic": float(bicx_f)},
                "fix23": {"th2": float(b_23.x[2]), "a": float(np.exp(b_23.x[0])), "b": float(np.exp(b_23.x[1])), "ll": float(llx_23), "bic": float(bicx_23)},
                "fix12": {"th2": float(b_12.x[2]), "a": float(np.exp(b_12.x[0])), "b": float(np.exp(b_12.x[1])), "ll": float(llx_12), "bic": float(bicx_12)},
            }

        summary["fits"][fname] = {
            "Ns": fNs, "held_out": hold_info, "ntot": ntot,
            "joint_free": {"theta": th_f, "se": se_th_f, "A": A_f, "ll": ll_f, "aic": aic_f, "bic": bic_f},
            "joint_23": {"A": A_23, "ll": ll_23, "aic": aic_23, "bic": bic_23, "lrt": lrt_23, "p": p_23},
            "joint_12": {"A": A_12, "ll": ll_12, "aic": aic_12, "bic": bic_12, "lrt": lrt_12, "p": p_12},
            "shape_only": {"theta": ths_f, "se": se_ths, "ll_free": lls_f, "ll_23": lls_23, "ll_12": lls_12},
            "ks_collapsed": {"free_p": float(ks_cf.pvalue), "p23": float(ks_c23.pvalue), "p12": float(ks_c12.pvalue)},
            "crossover": cx_info,
        }

    # Also print event-amplitude / irreversibility diagnostics vs N
    print("\n  Event-class diagnostics vs N (checks tiny reversible loops vs big irreversible drops):")
    print(f"    {'N':>6} {'frac_irr0':>9} {'med_dU':>10} {'q10_dU':>10} {'frac_dU>1e-2':>12} {'<x1|irr0>':>11} {'<x1|rev0>':>11} {'<x1|dU>1e-2>':>12} {'<x1|dU<1e-2>':>12}")
    for N in Ns:
        d = {k: np.concatenate(v) for k, v in by_N[N]["data"].items()}
        fnd = (d["found"] == 1) & (d["x1"] > 0)
        x = d["x1"][fnd]
        dU = d["dU_drop"][fnd]
        irr0 = d["irrev0_dr"][fnd] > 1e-4
        big = dU > 1e-2
        m_i = f"{np.mean(x[irr0]):11.4e}" if np.sum(irr0) > 2 else "        nan"
        m_r = f"{np.mean(x[~irr0]):11.4e}" if np.sum(~irr0) > 2 else "        nan"
        m_b = f"{np.mean(x[big]):12.4e}" if np.sum(big) > 2 else "         nan"
        m_s = f"{np.mean(x[~big]):12.4e}" if np.sum(~big) > 2 else "         nan"
        print(f"    {N:6d} {np.mean(irr0):9.3f} {np.median(dU):10.3e} {np.quantile(dU,0.1):10.3e} {np.mean(big):12.3f} {m_i} {m_r} {m_b} {m_s}")

    if out_json:
        with open(out_json, "w") as fp:
            json.dump(summary, fp, indent=2)
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="dataset")
    ap.add_argument("--fit-max-N", type=int, default=None)
    ap.add_argument("--out-json", default=None)
    ap.add_argument("files", nargs="+")
    args = ap.parse_args()
    expanded = []
    for pat in args.files:
        m = glob.glob(pat)
        expanded.extend(m if m else [pat])
    analyze_group(args.label, expanded, args.fit_max_N, args.out_json)
