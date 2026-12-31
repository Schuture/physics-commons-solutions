#!/usr/bin/env python3
"""
Pillar 1 & Pillar 2 statistical analysis for PC-002784:
  1. Donato+2004 (25 galaxies, 14 SPARC overlap) step-by-step audit
  2. Parodi (2018/2021) T>=8 late-type/dwarf reconciliation
  3. Uniform SPARC fits across profiles (Burkert, pISO, NFW, DC14, coreNFW)
     & Upsilon/distance prescriptions + Li+2020 cross-audit
  4. coreNFW prior-anchoring bias test (R_D-independent log rc vs eta * R_eff)
  5. Exact bivariate correlated-error hierarchical MLE (Kelly-style) with
     distance-covariance & fitting-error variance budget decomposition,
     plus high-precision (TRGB/Ceph/UMa/SN) vs Hubble-flow split & angular ratio test
  6. Left/right-censored Tobit regression (accounting for rc > R_last & rc < R_min)
  7. Partial correlations at fixed (V_flat, M_*, M_bar, R_last, SB_disk) with bootstrap CIs
  8. Mass-bin & HSB/LSB stratified analysis (specifically testing massive spirals & LSBs)

Saves summary JSON and CSV tables to results/.
"""
import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize, minimize_scalar
from scipy.special import ndtr, log_ndtr, logsumexp

import halo_models as hm


def ols_summary(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    n = len(x)
    if n < 5:
        return dict(N=int(n), r=np.nan, p_r=np.nan, rho=np.nan, p_rho=np.nan,
                    slope=np.nan, se_slope=np.nan, intercept=np.nan, se_int=np.nan, rms=np.nan)
    res = stats.linregress(x, y)
    rho, p_rho = stats.spearmanr(x, y)
    resid = y - (res.slope * x + res.intercept)
    rms = float(np.sqrt(np.mean(resid ** 2)))
    return dict(
        N=int(n),
        r=float(res.rvalue),
        p_r=float(res.pvalue),
        rho=float(rho),
        p_rho=float(p_rho),
        slope=float(res.slope),
        se_slope=float(res.stderr),
        intercept=float(res.intercept),
        se_int=float(res.intercept_stderr),
        rms=rms,
    )


def bivariate_kelly_mle(x, y, sx_phot, sy_fit, s_logD, n_boot=400, seed=42):
    """
    Exact bivariate correlated measurement-error hierarchical linear regression:
      x_true ~ N(mu_x, tau_x^2)
      y_true | x_true ~ N(alpha + beta * x_true, sigma_int^2)
      Sigma_i = [[sx_phot^2 + s_logD_i^2,  s_logD_i^2],
                 [s_logD_i^2,              sy_fit_i^2 + s_logD_i^2]]
    Returns MLE estimates, bootstrap 1-sigma CIs, and exact variance-covariance budget.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy_fit, dtype=float)
    sD = np.asarray(s_logD, dtype=float)
    sx2_p = np.full_like(x, float(sx_phot) ** 2)
    sD2 = sD ** 2
    sy2_f = sy ** 2

    def _fit_once(xv, yv, sx2p, sy2f, sd2):
        def nll(theta):
            alpha, beta, log_sig, mux, log_tau = theta
            sig2 = np.exp(2.0 * log_sig)
            tau2 = np.exp(2.0 * log_tau)
            c11 = tau2 + sx2p + sd2
            c22 = (beta ** 2) * tau2 + sig2 + sy2f + sd2
            c12 = beta * tau2 + sd2
            det = c11 * c22 - c12 ** 2
            if np.any(det <= 1e-18):
                return 1e30
            dx = xv - mux
            dy = yv - (alpha + beta * mux)
            quad = (c22 * dx**2 - 2.0 * c12 * dx * dy + c11 * dy**2) / det
            return 0.5 * float(np.sum(np.log(det) + quad))

        # Initial guess from OLS
        sl, ic = np.polyfit(xv, yv, 1)
        rms0 = max(np.std(yv - (sl * xv + ic)), 0.05)
        tau0 = max(np.std(xv), 0.1)
        x0 = [ic, sl, np.log(rms0), np.mean(xv), np.log(tau0)]
        bnds = [(-3.0, 3.0), (-2.0, 3.0), (np.log(1e-3), np.log(2.0)), (-2.0, 2.0), (np.log(0.05), np.log(2.0))]
        res = minimize(nll, x0, method="L-BFGS-B", bounds=bnds)
        alpha, beta, log_sig, mux, log_tau = res.x
        sig_int = float(np.exp(log_sig))
        tau_x = float(np.exp(log_tau))
        r_int = float((beta * tau_x) / np.sqrt((beta * tau_x)**2 + sig_int**2))
        return alpha, beta, sig_int, mux, tau_x, r_int

    alpha, beta, sig_int, mux, tau_x, r_int = _fit_once(x, y, sx2_p, sy2_f, sD2)

    # Bootstrap CIs
    rng = np.random.default_rng(seed)
    n = len(x)
    boots = []
    for _ in range(n_boot):
        ii = rng.integers(0, n, size=n)
        try:
            boots.append(_fit_once(x[ii], y[ii], sx2_p[ii], sy2_f[ii], sD2[ii]))
        except Exception:
            pass
    boots = np.array(boots)

    # Exact variance-covariance budget
    cov_tot = float(np.cov(x, y, ddof=0)[0, 1])
    var_y_tot = float(np.var(y, ddof=0))
    var_x_tot = float(np.var(x, ddof=0))
    mean_sD2 = float(np.mean(sD2))
    mean_sy2 = float(np.mean(sy2_f))
    mean_sx2p = float(np.mean(sx2_p))
    cov_int = float(beta * tau_x**2)
    var_y_signal = float((beta * tau_x)**2)
    var_y_int_scat = float(sig_int**2)

    return dict(
        N=int(n),
        alpha_int=float(alpha),
        se_alpha=float(np.std(boots[:, 0])),
        beta_int=float(beta),
        se_beta=float(np.std(boots[:, 1])),
        sigma_int=float(sig_int),
        se_sigma_int=float(np.std(boots[:, 2])),
        tau_x=float(tau_x),
        r_int=float(r_int),
        se_r_int=float(np.std(boots[:, 5])),
        # Variance-covariance decomposition
        cov_obs=cov_tot,
        cov_intrinsic=cov_int,
        cov_dist_err=mean_sD2,
        frac_cov_dist=float(mean_sD2 / max(cov_tot, 1e-12)),
        var_y_obs=var_y_tot,
        var_y_signal=var_y_signal,
        var_y_int_scat=var_y_int_scat,
        var_y_fit_err=mean_sy2,
        var_y_dist_err=mean_sD2,
        frac_vary_signal=float(var_y_signal / max(var_y_tot, 1e-12)),
        frac_vary_int_scat=float(var_y_int_scat / max(var_y_tot, 1e-12)),
        frac_vary_fit_err=float(mean_sy2 / max(var_y_tot, 1e-12)),
        frac_vary_dist_err=float(mean_sD2 / max(var_y_tot, 1e-12)),
        var_x_obs=var_x_tot,
        var_x_phot_err=mean_sx2p,
    )


def tobit_censored_regression(x, y, sy_fit, y_lo_bound, y_hi_bound, cens_lo, cens_hi,
                              n_boot=300, seed=42):
    """
    Left/right-censored Tobit regression accounting for galaxies whose core radius
    lies outside the observational radial window (rc < R_min left-censored;
    rc > R_last or hitting upper grid bound right-censored).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy_fit, dtype=float)
    ylo = np.asarray(y_lo_bound, dtype=float)
    yhi = np.asarray(y_hi_bound, dtype=float)
    clo = np.asarray(cens_lo, dtype=bool)
    chi = np.asarray(cens_hi, dtype=bool)
    unc = (~clo) & (~chi)

    def _fit_once(xv, yv, syv, ylov, yhiv, clov, chiv, uncv):
        def nll(theta):
            alpha, beta, log_sig = theta
            sig = np.exp(log_sig)
            mu = alpha + beta * xv
            ll = 0.0
            if np.any(uncv):
                tot_var = sig**2 + syv[uncv]**2
                ll += -0.5 * np.sum(np.log(2.0 * np.pi * tot_var) + (yv[uncv] - mu[uncv])**2 / tot_var)
            if np.any(chiv):
                # Right censored: y_true >= yhiv => P(Y >= yhiv) = Phi((mu - yhiv)/sig)
                z = (mu[chiv] - yhiv[chiv]) / sig
                ll += float(np.sum(log_ndtr(z)))
            if np.any(clov):
                # Left censored: y_true <= ylov => P(Y <= ylov) = Phi((ylov - mu)/sig)
                z = (ylov[clov] - mu[clov]) / sig
                ll += float(np.sum(log_ndtr(z)))
            return -ll

        x0 = [0.3, 0.6, np.log(0.35)]
        bnds = [(-3.0, 3.0), (-2.0, 3.0), (np.log(0.02), np.log(2.0))]
        res = minimize(nll, x0, method="L-BFGS-B", bounds=bnds)
        return float(res.x[0]), float(res.x[1]), float(np.exp(res.x[2]))

    a, b, s = _fit_once(x, y, sy, ylo, yhi, clo, chi, unc)
    rng = np.random.default_rng(seed)
    n = len(x)
    boots = []
    for _ in range(n_boot):
        ii = rng.integers(0, n, size=n)
        try:
            boots.append(_fit_once(x[ii], y[ii], sy[ii], ylo[ii], yhi[ii], clo[ii], chi[ii], unc[ii]))
        except Exception:
            pass
    boots = np.array(boots)
    return dict(
        N_total=int(n),
        N_uncens=int(np.sum(unc)),
        N_right_cens=int(np.sum(chi)),
        N_left_cens=int(np.sum(clo)),
        alpha=a, se_alpha=float(np.std(boots[:, 0])),
        beta=b, se_beta=float(np.std(boots[:, 1])),
        sigma_int=s, se_sigma_int=float(np.std(boots[:, 2])),
    )


def _inv_mills(z):
    """Numerically stable inverse Mills ratio phi(z) / Phi(z) for all real z."""
    log_phi = -0.9189385332046727 - 0.5 * z * z
    log_Phi = log_ndtr(z)
    return np.where(z > -30.0, np.exp(log_phi - log_Phi), -z - 1.0 / np.minimum(z, -1e-6))


def _mv_tobit_nll_and_grad(theta, Xuse, yv, sy2v, ylov, yhiv, clov, chiv, uncv):
    """Negative log-likelihood and exact analytical gradient for multivariable Tobit regression."""
    beta = theta[:-1]
    log_sig = theta[-1]
    sig = np.exp(log_sig)
    sig2 = sig * sig
    mu = Xuse @ beta

    ll = 0.0
    d_mu = np.zeros(len(yv))
    d_log_sig = 0.0

    if np.any(uncv):
        r = yv[uncv] - mu[uncv]
        tv = sig2 + sy2v[uncv]
        inv_tv = 1.0 / tv
        ll += -0.5 * np.sum(np.log(2.0 * np.pi * tv) + r * r * inv_tv)
        d_mu[uncv] = r * inv_tv
        d_log_sig += float(np.sum((-inv_tv + r * r * inv_tv * inv_tv) * sig2))

    if np.any(chiv):
        z = (mu[chiv] - yhiv[chiv]) / sig
        ll += float(np.sum(log_ndtr(z)))
        im = _inv_mills(z)
        d_mu[chiv] = im / sig
        d_log_sig += float(np.sum(-im * z))

    if np.any(clov):
        z = (ylov[clov] - mu[clov]) / sig
        ll += float(np.sum(log_ndtr(z)))
        im = _inv_mills(z)
        d_mu[clov] = -im / sig
        d_log_sig += float(np.sum(-im * z))

    grad = np.empty_like(theta)
    grad[:-1] = -(Xuse.T @ d_mu)
    grad[-1] = -d_log_sig
    return -float(ll), grad


def multivariable_tobit_regression(X, y, sy_fit, y_lo_bound, y_hi_bound, cens_lo, cens_hi,
                                   n_boot=400, seed=42):
    """
    Left/right-censored multivariable Tobit regression:
      y_true | X ~ N(b0 + b_x * X[:,0] + Z @ b_Z, sigma_int^2)
    with measurement variance sy_fit^2 on uncensored points and exact analytical
    gradients. Reports partial slope b_x, implied intrinsic partial correlation
    r_part = (b_x * sd(r_x)) / sqrt((b_x * sd(r_x))^2 + sigma_int^2),
    likelihood-ratio p-value for H0: b_x = 0, and bootstrap 95% CIs.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy_fit, dtype=float)
    ylo = np.asarray(y_lo_bound, dtype=float)
    yhi = np.asarray(y_hi_bound, dtype=float)
    clo = np.asarray(cens_lo, dtype=bool)
    chi = np.asarray(cens_hi, dtype=bool)
    unc = (~clo) & (~chi)
    n, p = X.shape
    Xd = np.column_stack([np.ones(n), X])
    sy2 = sy * sy

    Z = X[:, 1:]
    AZ = np.column_stack([np.ones(n), Z])
    rx = X[:, 0] - AZ @ np.linalg.lstsq(AZ, X[:, 0], rcond=None)[0]
    sd_rx = float(np.std(rx, ddof=0))

    def _fit(Xdv, yv, sy2v, ylov, yhiv, clov, chiv, uncv, init_th=None, fix_bx_zero=False):
        Xuse = np.delete(Xdv, 1, axis=1) if fix_bx_zero else Xdv
        k = Xuse.shape[1]
        if init_th is None:
            if np.sum(uncv) > k + 1:
                b0 = np.linalg.lstsq(Xuse[uncv], yv[uncv], rcond=None)[0]
                s0 = max(float(np.std(yv[uncv] - Xuse[uncv] @ b0)), 0.05)
            else:
                b0 = np.zeros(k)
                s0 = 0.3
            x0 = np.append(b0, np.log(s0))
        else:
            x0 = init_th
        bnds = [(-15.0, 15.0)] * k + [(np.log(0.02), np.log(2.0))]
        res = minimize(
            _mv_tobit_nll_and_grad, x0,
            args=(Xuse, yv, sy2v, ylov, yhiv, clov, chiv, uncv),
            jac=True, method="L-BFGS-B", bounds=bnds
        )
        return res.x, float(res.fun)

    th_full, nll_full = _fit(Xd, y, sy2, ylo, yhi, clo, chi, unc, None, False)
    th_null, nll_null = _fit(Xd, y, sy2, ylo, yhi, clo, chi, unc, None, True)
    lrt = max(2.0 * (nll_null - nll_full), 0.0)
    p_lrt = float(stats.chi2.sf(lrt, df=1))
    bx = float(th_full[1])
    sig = float(np.exp(th_full[-1]))
    r_part = float((bx * sd_rx) / np.sqrt((bx * sd_rx) ** 2 + sig ** 2))

    rng = np.random.default_rng(seed)
    b_bx, b_sig, b_rp = np.empty(n_boot), np.empty(n_boot), np.empty(n_boot)
    for m in range(n_boot):
        ii = rng.integers(0, n, size=n)
        th_b, _ = _fit(Xd[ii], y[ii], sy2[ii], ylo[ii], yhi[ii], clo[ii], chi[ii], unc[ii], th_full, False)
        bxi = float(th_b[1])
        sigi = float(np.exp(th_b[-1]))
        AZi = np.column_stack([np.ones(n), X[ii, 1:]])
        rxi = X[ii, 0] - AZi @ np.linalg.lstsq(AZi, X[ii, 0], rcond=None)[0]
        sd_rxi = float(np.std(rxi, ddof=0))
        b_bx[m] = bxi
        b_sig[m] = sigi
        b_rp[m] = (bxi * sd_rxi) / np.sqrt((bxi * sd_rxi) ** 2 + sigi ** 2)

    return dict(
        N_total=int(n),
        N_uncens=int(np.sum(unc)),
        N_right_cens=int(np.sum(chi)),
        N_left_cens=int(np.sum(clo)),
        bx=bx,
        se_bx=float(np.std(b_bx)),
        bx_ci95=[float(np.percentile(b_bx, 2.5)), float(np.percentile(b_bx, 97.5))],
        sigma_int=sig,
        se_sigma_int=float(np.std(b_sig)),
        r_part=r_part,
        se_r_part=float(np.std(b_rp)),
        r_part_ci95=[float(np.percentile(b_rp, 2.5)), float(np.percentile(b_rp, 97.5))],
        lrt=lrt,
        p_lrt=p_lrt,
    )


def _compute_profile_curve_1d(rc, has_bul, profile="burkert", y_mode="sps", log_rc_grid=None):
    """Compute exact 1D profile-likelihood curve Delta L(log_rc) on log_rc_grid."""
    if log_rc_grid is None:
        log_rc_grid = np.linspace(-1.5, 2.0, 71)
    r, vobs, ev = rc["R"].values, rc["Vobs"].values, rc["e_Vobs"].values
    vgas, vdisk, vbul = rc["Vgas"].values, rc["Vdisk"].values, rc["Vbul"].values
    v2_fn = hm.v2_burkert_rho_rc if profile == "burkert" else hm.v2_piso_rho_rc
    inv_ev2 = 1.0 / (ev ** 2)
    shapes = np.array([v2_fn(r, 0.0, lrc) for lrc in log_rc_grid])
    v2_bar0 = vgas * np.abs(vgas) + 0.5 * vdisk * np.abs(vdisk) + (0.7 if has_bul else 0.0) * vbul * np.abs(vbul)
    pl = np.empty(len(log_rc_grid))
    for i, shape in enumerate(shapes):
        def obj_rho(lrho):
            vtot = np.sqrt(np.maximum(v2_bar0 + (10.0 ** lrho) * shape, 0.0))
            return np.sum(((vobs - vtot) ** 2) * inv_ev2)
        res_r = minimize_scalar(obj_rho, bounds=(-5.0, 1.5), method="bounded")
        if y_mode == "fix":
            pl[i] = float(res_r.fun)
        else:
            lrho_init = float(res_r.x)
            if has_bul:
                x0 = [lrho_init, np.log10(0.5), np.log10(0.7)]
                bnds = [(-5.0, 1.5), (np.log10(0.1), np.log10(1.5)), (np.log10(0.1), np.log10(1.5))]
            else:
                x0 = [lrho_init, np.log10(0.5)]
                bnds = [(-5.0, 1.5), (np.log10(0.1), np.log10(1.5))]
            def obj_y(th):
                yd = 10.0 ** th[1]
                yb = (10.0 ** th[2]) if has_bul else 0.0
                v2b = vgas * np.abs(vgas) + yd * vdisk * np.abs(vdisk) + yb * vbul * np.abs(vbul)
                vtot = np.sqrt(np.maximum(v2b + (10.0 ** th[0]) * shape, 0.0))
                val = np.sum(((vobs - vtot) ** 2) * inv_ev2) + ((th[1] - np.log10(0.5)) / 0.1) ** 2
                if has_bul:
                    val += ((th[2] - np.log10(0.7)) / 0.1) ** 2
                return val
            pl[i] = float(minimize(obj_y, x0, method="L-BFGS-B", bounds=bnds).fun)
    return pl - np.min(pl)


def profile_likelihood_partial_regression(X, y, sy, hit_hi_mask, pl_curves, log_rc_grid):
    """
    Exact hierarchical marginalization for partial regression:
      - Interior-bound galaxies (~hit_hi_mask): Gaussian N(mu_i, sigma_int^2 + sy_i^2)
      - Open-upper-bound galaxies (hit_hi_mask): direct numerical integration of
        exp(-0.5 * Delta L_i(lrc)) * N(lrc | mu_i, sigma_int^2) over [-1.5, 2.0]
        plus analytical flat-likelihood upper tail over (2.0, +inf).
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy, dtype=float)
    int_mask = ~np.asarray(hit_hi_mask, dtype=bool)
    n = len(y)
    Xd = np.column_stack([np.ones(n), X])
    dlrc = float(log_rc_grid[1] - log_rc_grid[0])

    Z = X[:, 1:]
    AZ = np.column_stack([np.ones(n), Z])
    sd_rx = float(np.std(X[:, 0] - AZ @ np.linalg.lstsq(AZ, X[:, 0], rcond=None)[0], ddof=0))

    def _fit(fix_zero=False):
        Xuse = np.delete(Xd, 1, axis=1) if fix_zero else Xd
        k = Xuse.shape[1]
        def nll(th):
            beta, sig = th[:-1], np.exp(th[-1])
            mu = Xuse @ beta
            tv = sig ** 2 + sy[int_mask] ** 2
            ll = -0.5 * np.sum(np.log(2.0 * np.pi * tv) + (y[int_mask] - mu[int_mask]) ** 2 / tv)
            for idx, pl in pl_curves.items():
                log_p = -0.5 * pl - 0.5 * np.log(2.0 * np.pi * sig ** 2) - 0.5 * ((log_rc_grid - mu[idx]) / sig) ** 2
                log_box = float(logsumexp(log_p)) + np.log(dlrc)
                log_tail = -0.5 * float(pl[-1]) + float(log_ndtr((mu[idx] - log_rc_grid[-1]) / sig))
                ll += float(np.logaddexp(log_box, log_tail))
            return -float(ll)
        x0 = np.append(np.zeros(k), np.log(0.3))
        bnds = [(-15.0, 15.0)] * k + [(np.log(0.02), np.log(2.0))]
        res = minimize(nll, x0, method="L-BFGS-B", bounds=bnds)
        return res.x, float(res.fun), nll

    th1, n1, nll_full = _fit(False)
    th0, n0, _ = _fit(True)
    lrt = max(2.0 * (n0 - n1), 0.0)
    p_lrt = float(stats.chi2.sf(lrt, df=1))
    bx = float(th1[1])
    sig = float(np.exp(th1[-1]))
    r_part = float((bx * sd_rx) / np.sqrt((bx * sd_rx) ** 2 + sig ** 2))

    # Numerical Hessian SE for bx
    dim = len(th1)
    eps = 1e-4
    H = np.zeros((dim, dim))
    f0 = nll_full(th1)
    for a in range(dim):
        ea = np.zeros(dim); ea[a] = eps
        H[a, a] = (nll_full(th1 + ea) - 2.0 * f0 + nll_full(th1 - ea)) / (eps ** 2)
        for b in range(a + 1, dim):
            eb = np.zeros(dim); eb[b] = eps
            v = (nll_full(th1 + ea + eb) - nll_full(th1 + ea - eb)
                 - nll_full(th1 - ea + eb) + nll_full(th1 - ea - eb)) / (4.0 * eps ** 2)
            H[a, b] = H[b, a] = v
    try:
        cov = np.linalg.inv(H)
        se_bx = float(np.sqrt(max(cov[1, 1], 0.0)))
    except Exception:
        se_bx = np.nan

    return dict(
        N_total=int(n),
        N_interior=int(np.sum(int_mask)),
        N_hit_hi=int(len(pl_curves)),
        bx=bx,
        se_bx_hess=se_bx,
        sigma_int=sig,
        r_part=r_part,
        lrt=lrt,
        p_lrt=p_lrt,
    )


def _deconvolve_covariate_dist(W_obs, s_logD, a_vec):
    """
    Estimate deconvolved covariate covariance Sigma_W = Cov(W_obs) - mean(s_D^2) a a^T
    and return conditional Gaussian moments (m_d, s_d2) of delta_i | W_obs_i together
    with deconvolved sd(x_true | Z_true). Reduces identically to (0, 0, sd(rx)) when s_logD = 0.
    """
    W_obs = np.asarray(W_obs, dtype=float)
    s_logD = np.asarray(s_logD, dtype=float)
    a_vec = np.asarray(a_vec, dtype=float)
    mu_w = np.mean(W_obs, axis=0)
    S_obs = np.cov(W_obs.T, ddof=0)
    S_true = S_obs - float(np.mean(s_logD ** 2)) * np.outer(a_vec, a_vec)
    eigvals, eigvecs = np.linalg.eigh(S_true)
    S_true = (eigvecs * np.maximum(eigvals, 1e-6)) @ eigvecs.T
    S_inv = np.linalg.inv(S_true)
    a_Sa = float(a_vec @ S_inv @ a_vec)
    s_pos = s_logD > 1e-9
    s_d2 = np.zeros_like(s_logD)
    s_d2[s_pos] = 1.0 / (1.0 / (s_logD[s_pos] ** 2) + a_Sa)
    m_d = s_d2 * ((W_obs - mu_w) @ (S_inv @ a_vec))
    sd_xZ = float(np.sqrt(max(
        S_true[0, 0] - float(S_true[0, 1:] @ np.linalg.solve(S_true[1:, 1:], S_true[0, 1:])),
        1e-9,
    )))
    return m_d, s_d2, sd_xZ


def _joint_dist_tobit_nll(theta, Xuse, a_use, yv, sy2v, ylov, yhiv, clov, chiv, uncv, m_d, s_d2):
    """
    Exact closed-form negative log-likelihood for multivariable Tobit regression
    jointly marginalizing correlated distance error delta_i ~ N(0, s_logD_i^2)
    where y_obs = y_true + delta and W_obs = W_true + a * delta.
    Conditional on W_obs, delta_i ~ N(m_d_i, s_d2_i), so y_obs* | W_obs is exact Gaussian
    with mean Xuse @ beta + c_d * m_d and latent variance sig^2 + c_d^2 * s_d2.
    """
    beta = theta[:-1]
    sig = np.exp(theta[-1])
    c_d = 1.0 - float(np.dot(beta[1:], a_use))
    mu_c = Xuse @ beta + c_d * m_d
    sig_c2 = sig * sig + (c_d * c_d) * s_d2
    ll = 0.0
    if np.any(uncv):
        tv = sig_c2[uncv] + sy2v[uncv]
        r = yv[uncv] - mu_c[uncv]
        ll += -0.5 * float(np.sum(np.log(2.0 * np.pi * tv) + r * r / tv))
    if np.any(chiv):
        sc = np.sqrt(np.maximum(sig_c2[chiv], 1e-12))
        ll += float(np.sum(log_ndtr((mu_c[chiv] - yhiv[chiv]) / sc)))
    if np.any(clov):
        sc = np.sqrt(np.maximum(sig_c2[clov], 1e-12))
        ll += float(np.sum(log_ndtr((ylov[clov] - mu_c[clov]) / sc)))
    return -float(ll)


def joint_dist_tobit_regression(X, y, sy_fit, y_lo_bound, y_hi_bound, cens_lo, cens_hi,
                                s_logD, a_vec):
    """
    Closed-form joint correlated-distance-error + left/right-censored multivariable Tobit MLE
    (exact to <1e-12 vs 21-point Gauss-Hermite quadrature over delta_logD).
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy_fit, dtype=float)
    ylo = np.asarray(y_lo_bound, dtype=float)
    yhi = np.asarray(y_hi_bound, dtype=float)
    clo = np.asarray(cens_lo, dtype=bool)
    chi = np.asarray(cens_hi, dtype=bool)
    unc = (~clo) & (~chi)
    s_logD = np.asarray(s_logD, dtype=float)
    a_vec = np.asarray(a_vec, dtype=float)
    n = len(y)
    Xd = np.column_stack([np.ones(n), X])
    sy2 = sy * sy
    m_d, s_d2, sd_xZ = _deconvolve_covariate_dist(X, s_logD, a_vec)

    def _fit(fix_zero=False):
        Xuse = np.delete(Xd, 1, axis=1) if fix_zero else Xd
        a_use = np.delete(a_vec, 0) if fix_zero else a_vec
        k = Xuse.shape[1]
        if np.sum(unc) > k + 1:
            b0 = np.linalg.lstsq(Xuse[unc], y[unc], rcond=None)[0]
            s0 = max(float(np.std(y[unc] - Xuse[unc] @ b0)), 0.05)
        else:
            b0 = np.zeros(k)
            s0 = 0.3
        x0 = np.append(b0, np.log(s0))
        bnds = [(-15.0, 15.0)] * k + [(np.log(0.02), np.log(2.0))]
        res = minimize(
            _joint_dist_tobit_nll, x0,
            args=(Xuse, a_use, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2),
            method="L-BFGS-B", bounds=bnds,
        )
        return res.x, float(res.fun)

    th_full, nll_full = _fit(False)
    th_null, nll_null = _fit(True)
    lrt = max(2.0 * (nll_null - nll_full), 0.0)
    p_lrt = float(stats.chi2.sf(lrt, df=1))
    bx = float(th_full[1])
    sig = float(np.exp(th_full[-1]))
    r_part = float((bx * sd_xZ) / np.sqrt((bx * sd_xZ) ** 2 + sig ** 2))

    # Numerical Hessian SE on bx
    dim = len(th_full)
    eps = 1e-4
    H = np.zeros((dim, dim))
    f0 = _joint_dist_tobit_nll(th_full, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
    for a in range(dim):
        ea = np.zeros(dim); ea[a] = eps
        fp = _joint_dist_tobit_nll(th_full + ea, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
        fm = _joint_dist_tobit_nll(th_full - ea, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
        H[a, a] = (fp - 2.0 * f0 + fm) / (eps ** 2)
        for b in range(a + 1, dim):
            eb = np.zeros(dim); eb[b] = eps
            v = (
                _joint_dist_tobit_nll(th_full + ea + eb, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
                - _joint_dist_tobit_nll(th_full + ea - eb, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
                - _joint_dist_tobit_nll(th_full - ea + eb, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
                + _joint_dist_tobit_nll(th_full - ea - eb, Xd, a_vec, y, sy2, ylo, yhi, clo, chi, unc, m_d, s_d2)
            ) / (4.0 * eps ** 2)
            H[a, b] = H[b, a] = v
    try:
        se_bx = float(np.sqrt(max(np.linalg.inv(H)[1, 1], 0.0)))
    except Exception:
        se_bx = np.nan

    return dict(
        N_total=int(n),
        N_uncens=int(np.sum(unc)),
        N_right_cens=int(np.sum(chi)),
        N_left_cens=int(np.sum(clo)),
        bx=bx,
        se_bx_hess=se_bx,
        sigma_int=sig,
        r_part=r_part,
        lrt=lrt,
        p_lrt=p_lrt,
    )


def profile_likelihood_partial_regression_joint_dist(X, y, sy, hit_hi_mask, pl_curves,
                                                   log_rc_grid, s_logD, a_vec):
    """
    Exact 1D profile-likelihood hierarchical partial regression jointly deconvolving
    correlated galaxy distance errors delta_i ~ N(0, s_logD_i^2).
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy, dtype=float)
    int_mask = ~np.asarray(hit_hi_mask, dtype=bool)
    n = len(y)
    Xd = np.column_stack([np.ones(n), X])
    dlrc = float(log_rc_grid[1] - log_rc_grid[0])
    m_d, s_d2, sd_xZ = _deconvolve_covariate_dist(X, s_logD, a_vec)

    def _fit(fix_zero=False):
        Xuse = np.delete(Xd, 1, axis=1) if fix_zero else Xd
        a_use = np.delete(a_vec, 0) if fix_zero else a_vec
        k = Xuse.shape[1]
        def nll(th):
            beta, sig = th[:-1], np.exp(th[-1])
            c_d = 1.0 - float(np.dot(beta[1:], a_use))
            mu_c = Xuse @ beta + c_d * m_d
            sig_c2 = sig ** 2 + (c_d ** 2) * s_d2
            tv = sig_c2[int_mask] + sy[int_mask] ** 2
            ll = -0.5 * np.sum(np.log(2.0 * np.pi * tv) + (y[int_mask] - mu_c[int_mask]) ** 2 / tv)
            for idx, pl in pl_curves.items():
                sc = float(np.sqrt(max(sig_c2[idx], 1e-12)))
                log_p = -0.5 * pl - 0.5 * np.log(2.0 * np.pi * sc ** 2) - 0.5 * ((log_rc_grid - mu_c[idx]) / sc) ** 2
                log_box = float(logsumexp(log_p)) + np.log(dlrc)
                log_tail = -0.5 * float(pl[-1]) + float(log_ndtr((mu_c[idx] - log_rc_grid[-1]) / sc))
                ll += float(np.logaddexp(log_box, log_tail))
            return -float(ll)
        x0 = np.append(np.zeros(k), np.log(0.3))
        bnds = [(-15.0, 15.0)] * k + [(np.log(0.02), np.log(2.0))]
        res = minimize(nll, x0, method="L-BFGS-B", bounds=bnds)
        return res.x, float(res.fun), nll

    th1, n1, nll_full = _fit(False)
    th0, n0, _ = _fit(True)
    lrt = max(2.0 * (n0 - n1), 0.0)
    p_lrt = float(stats.chi2.sf(lrt, df=1))
    bx = float(th1[1])
    sig = float(np.exp(th1[-1]))
    r_part = float((bx * sd_xZ) / np.sqrt((bx * sd_xZ) ** 2 + sig ** 2))

    dim = len(th1)
    eps = 1e-4
    H = np.zeros((dim, dim))
    f0 = nll_full(th1)
    for a in range(dim):
        ea = np.zeros(dim); ea[a] = eps
        H[a, a] = (nll_full(th1 + ea) - 2.0 * f0 + nll_full(th1 - ea)) / (eps ** 2)
        for b in range(a + 1, dim):
            eb = np.zeros(dim); eb[b] = eps
            v = (nll_full(th1 + ea + eb) - nll_full(th1 + ea - eb)
                 - nll_full(th1 - ea + eb) + nll_full(th1 - ea - eb)) / (4.0 * eps ** 2)
            H[a, b] = H[b, a] = v
    try:
        se_bx = float(np.sqrt(max(np.linalg.inv(H)[1, 1], 0.0)))
    except Exception:
        se_bx = np.nan

    return dict(
        N_total=int(n),
        N_interior=int(np.sum(int_mask)),
        N_hit_hi=int(len(pl_curves)),
        bx=bx,
        se_bx_hess=se_bx,
        sigma_int=sig,
        r_part=r_part,
        lrt=lrt,
        p_lrt=p_lrt,
    )


def partial_corr_boot(x, y, Z, n_boot=2000, seed=42):
    """Partial Pearson r, Spearman rho, and OLS partial slope of y on x controlling for Z, with bootstrap CIs."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Z = np.asarray(Z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    m = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), axis=1)
    x, y, Z = x[m], y[m], Z[m]
    n = len(x)
    A = np.column_stack([np.ones(n), Z])
    rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    rp, pp = stats.pearsonr(rx, ry)
    rs, ps = stats.spearmanr(rx, ry)
    # Also partial regression slope b_x in y ~ 1 + x + Z
    Xfull = np.column_stack([np.ones(n), x, Z])
    coef = np.linalg.lstsq(Xfull, y, rcond=None)[0]
    bx = float(coef[1])

    rng = np.random.default_rng(seed)
    brp, brs, bbx = np.empty(n_boot), np.empty(n_boot), np.empty(n_boot)
    for k in range(n_boot):
        ii = rng.integers(0, n, size=n)
        Ai = np.column_stack([np.ones(n), Z[ii]])
        rxi = x[ii] - Ai @ np.linalg.lstsq(Ai, x[ii], rcond=None)[0]
        ryi = y[ii] - Ai @ np.linalg.lstsq(Ai, y[ii], rcond=None)[0]
        brp[k] = np.corrcoef(rxi, ryi)[0, 1]
        brs[k] = stats.spearmanr(rxi, ryi)[0]
        Xf = np.column_stack([np.ones(n), x[ii], Z[ii]])
        bbx[k] = np.linalg.lstsq(Xf, y[ii], rcond=None)[0][1]

    return dict(
        N=int(n),
        r=float(rp), p_r=float(pp),
        r_ci95=[float(np.percentile(brp, 2.5)), float(np.percentile(brp, 97.5))],
        rho=float(rs), p_rho=float(ps),
        rho_ci95=[float(np.percentile(brs, 2.5)), float(np.percentile(brs, 97.5))],
        slope_x=bx, se_slope_x=float(np.std(bbx)),
    )


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "data")
    res_dir = os.path.join(base_dir, "results")

    sp, mm = hm.load_sparc(data_dir)
    fits = pd.read_csv(os.path.join(res_dir, "sparc_uniform_fits.csv"))
    df = sp.merge(fits, on="Galaxy")

    # Merge Li+2020 Burkert & pISO & NFW & DC14 & coreNFW
    for mname in ["Burkert", "pISO", "NFW_Flat", "NFW_LCDM", "DC14_LCDM", "coreNFW_LCDM"]:
        lt = hm.load_li2020(data_dir, mname)
        lt = lt[["Galaxy", "rs", "e_rs", "D_fit", "Ydisk", "log_rhos", "log_M200", "Chi2_red"]].rename(
            columns={c: f"li_{mname}_{c}" for c in ["rs", "e_rs", "D_fit", "Ydisk", "log_rhos", "log_M200", "Chi2_red"]}
        )
        df = df.merge(lt, on="Galaxy", how="left")

    don = pd.read_csv(os.path.join(data_dir, "donato2004_table1.csv"))

    out = {}

    # =========================================================================
    # 1. DONATO+2004 AUDIT (All 25 + 14 SPARC overlap step-by-step)
    # =========================================================================
    d_all = ols_summary(np.log10(don["RD_D04"]), np.log10(don["RC_D04"]))
    ov = don.merge(df, on="Galaxy", how="inner")
    don_audit = {
        "Donato2004_all25": d_all,
        "Donato2004_overlap14_orig": ols_summary(np.log10(ov["RD_D04"]), np.log10(ov["RC_D04"])),
        "Overlap14_D04RC_vs_SPARCRD": ols_summary(np.log10(ov["Rdisk"]), np.log10(ov["RC_D04"])),
        "Overlap14_our_pISO_maxD": ols_summary(np.log10(ov["Rdisk"]), ov["piso_maxD_log_rc"]),
        "Overlap14_our_pISO_sps": ols_summary(np.log10(ov["Rdisk"]), ov["piso_sps_log_rc"]),
        "Overlap14_our_pISO_fixY": ols_summary(np.log10(ov["Rdisk"]), ov["piso_fixY_log_rc"]),
        "Overlap14_our_Burk_maxD": ols_summary(np.log10(ov["Rdisk"]), ov["burk_maxD_log_rc"]),
        "Overlap14_our_Burk_sps": ols_summary(np.log10(ov["Rdisk"]), ov["burk_sps_log_rc"]),
        "Overlap14_our_Burk_fixY": ols_summary(np.log10(ov["Rdisk"]), ov["burk_fixY_log_rc"]),
        "Overlap14_Li20_pISO_RdiskSPARC": ols_summary(np.log10(ov["Rdisk"]), np.log10(ov["li_pISO_rs"])),
        "Overlap14_Li20_pISO_RdiskDfit": ols_summary(np.log10(ov["Rdisk"] * ov["li_pISO_D_fit"] / ov["D"]), np.log10(ov["li_pISO_rs"])),
        "Overlap14_Li20_Burk_RdiskSPARC": ols_summary(np.log10(ov["Rdisk"]), np.log10(ov["li_Burkert_rs"])),
        "Overlap14_Li20_Burk_RdiskDfit": ols_summary(np.log10(ov["Rdisk"] * ov["li_Burkert_D_fit"] / ov["D"]), np.log10(ov["li_Burkert_rs"])),
    }
    out["donato_audit"] = don_audit
    ov[["Galaxy", "D04_type", "RD_D04", "Rdisk", "RC_D04", "piso_maxD_rc", "piso_sps_rc",
        "burk_sps_rc", "li_pISO_rs", "li_Burkert_rs", "Rlast", "Vflat", "Q"]].to_csv(
        os.path.join(res_dir, "donato_overlap14.csv"), index=False
    )

    # =========================================================================
    # 2. FULL SAMPLE MATRIX: PRESCRIPTIONS x SAMPLE CUTS (incl. Parodi T>=8)
    # =========================================================================
    clean_mask = (df["Q"] <= 2) & (df["Inc"] >= 30.0) & (df["Npts"] >= 6)
    q1_mask = (df["Q"] == 1) & (df["Inc"] >= 30.0) & (df["Npts"] >= 6)
    parodi_mask = (df["T"] >= 8) & (df["Npts"] >= 4) & (~df["Galaxy"].isin(["CamB", "PGC51017"]))
    spiral_mask = (df["T"] <= 7) & clean_mask
    d_highprec_mask = clean_mask & (df["f_D"].isin([2, 3, 4, 5]))
    d_hflow_mask = clean_mask & (df["f_D"] == 1)
    donato_like_mask = clean_mask & (df["Rlast"] >= 3.2 * df["Rdisk"])

    sample_matrix = []
    prescriptions = [
        ("Burk_fixY_fixD", "burk_fixY_log_rc", "burk_fixY_e_log_rc", "burk_fixY_rc_gt_rlast", "burk_fixY_hit_hi", "burk_fixY_hit_lo", "Rdisk"),
        ("Burk_spsY_fixD", "burk_sps_log_rc", "burk_sps_e_log_rc", "burk_sps_rc_gt_rlast", "burk_sps_hit_hi", "burk_sps_hit_lo", "Rdisk"),
        ("Burk_freeY_fixD", "burk_freeY_log_rc", "burk_freeY_e_log_rc", "burk_freeY_rc_gt_rlast", "burk_freeY_hit_hi", "burk_freeY_hit_lo", "Rdisk"),
        ("Burk_maxD_fixD", "burk_maxD_log_rc", "burk_maxD_e_log_rc", "burk_maxD_rc_gt_rlast", "burk_maxD_hit_hi", "burk_maxD_hit_lo", "Rdisk"),
        ("Burk_freeDi_RDorig", "burk_freeDi_log_rc", None, None, None, None, "Rdisk"),
        ("Burk_freeDi_RDfit", "burk_freeDi_log_rc", None, None, None, None, "Rdisk_burk_freeDi"),
        ("pISO_fixY_fixD", "piso_fixY_log_rc", "piso_fixY_e_log_rc", "piso_fixY_rc_gt_rlast", "piso_fixY_hit_hi", "piso_fixY_hit_lo", "Rdisk"),
        ("pISO_spsY_fixD", "piso_sps_log_rc", "piso_sps_e_log_rc", "piso_sps_rc_gt_rlast", "piso_sps_hit_hi", "piso_sps_hit_lo", "Rdisk"),
        ("pISO_freeY_fixD", "piso_freeY_log_rc", "piso_freeY_e_log_rc", "piso_freeY_rc_gt_rlast", "piso_freeY_hit_hi", "piso_freeY_hit_lo", "Rdisk"),
        ("pISO_maxD_fixD", "piso_maxD_log_rc", "piso_maxD_e_log_rc", "piso_maxD_rc_gt_rlast", "piso_maxD_hit_hi", "piso_maxD_hit_lo", "Rdisk"),
        ("pISO_freeDi_RDorig", "piso_freeDi_log_rc", None, None, None, None, "Rdisk"),
        ("pISO_freeDi_RDfit", "piso_freeDi_log_rc", None, None, None, None, "Rdisk_piso_freeDi"),
        ("Li20_Burk_RDorig", "li_Burkert_log_rs", None, None, None, None, "Rdisk"),
        ("Li20_Burk_RDfit", "li_Burkert_log_rs", None, None, None, None, "Rdisk_li_Burk"),
        ("Li20_pISO_RDorig", "li_pISO_log_rs", None, None, None, None, "Rdisk"),
        ("Li20_pISO_RDfit", "li_pISO_log_rs", None, None, None, None, "Rdisk_li_pISO"),
        ("coreNFW_free_rc_med", "cnfw_free_log_rc_med", "cnfw_free_e_log_rc", None, None, None, "Rdisk"),
        ("coreNFW_free_rc_MAP", "cnfw_free_log_rc_map", "cnfw_free_e_log_rc", None, None, None, "Rdisk"),
        ("coreNFW_etaReff_med", "cnfw_eta_log_rc_med", "cnfw_eta_e_log_rc", None, None, None, "Rdisk"),
        ("coreNFW_etaReff_MAP", "cnfw_eta_log_rc_map", "cnfw_eta_e_log_rc", None, None, None, "Rdisk"),
    ]
    df["Rdisk_burk_freeDi"] = df["Rdisk"] * (df["burk_freeDi_D_fit"] / df["D"])
    df["Rdisk_piso_freeDi"] = df["Rdisk"] * (df["piso_freeDi_D_fit"] / df["D"])
    df["Rdisk_li_Burk"] = df["Rdisk"] * (df["li_Burkert_D_fit"] / df["D"])
    df["Rdisk_li_pISO"] = df["Rdisk"] * (df["li_pISO_D_fit"] / df["D"])
    df["li_Burkert_log_rs"] = np.log10(np.maximum(df["li_Burkert_rs"], 1e-4))
    df["li_pISO_log_rs"] = np.log10(np.maximum(df["li_pISO_rs"], 1e-4))

    for pname, ycol, ecol, gtcol, hicol, locol, xcol in prescriptions:
        subsets = [
            ("All_175", np.ones(len(df), dtype=bool)),
            ("Clean_Q12_i30_N6", clean_mask),
            ("Q1_only", q1_mask),
            ("Parodi_Tge8", parodi_mask),
            ("Spirals_Tle7", spiral_mask),
            ("Dist_HighPrec", d_highprec_mask),
            ("Dist_HubbleFlow", d_hflow_mask),
            ("Extended_Rlast_ge_3p2RD", donato_like_mask),
        ]
        if ecol is not None and gtcol is not None:
            wc = clean_mask & (df[ecol] < 0.25) & (~df[gtcol]) & (~df[hicol]) & (~df[locol])
            wc_loose = clean_mask & (df[ecol] < 0.35) & (~df[hicol]) & (~df[locol])
            wc_tight = clean_mask & (df[ecol] < 0.15) & (~df[gtcol]) & (~df[hicol]) & (~df[locol])
            subsets.extend([
                ("WellConstr_e0p25_inRlast", wc),
                ("WellConstr_e0p35_noBnd", wc_loose),
                ("WellConstr_e0p15_inRlast", wc_tight),
            ])
        for sname, m in subsets:
            sub = df[m]
            st = ols_summary(np.log10(sub[xcol]), sub[ycol])
            st["prescription"] = pname
            st["subset"] = sname
            sample_matrix.append(st)

    smat_df = pd.DataFrame(sample_matrix)
    smat_df.to_csv(os.path.join(res_dir, "sparc_rc_rd_matrix.csv"), index=False)

    # =========================================================================
    # 3. EXACT CORRELATED-ERROR KELLY MLE & VARIANCE-COVARIANCE BUDGET
    # =========================================================================
    kelly_results = {}
    for prof, ptag in [("Burkert", "burk_sps"), ("pISO", "piso_sps"), ("Burkert_fixY", "burk_fixY"), ("Burkert_maxD", "burk_maxD")]:
        for sname, m in [
            ("Clean_all", clean_mask),
            ("Clean_noBnd", clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("WellConstr_e0p25_inRlast", clean_mask & (df[f"{ptag}_e_log_rc"] < 0.25) & (~df[f"{ptag}_rc_gt_rlast"]) & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Dist_HighPrec_noBnd", d_highprec_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Dist_HubbleFlow_noBnd", d_hflow_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Parodi_Tge8_noBnd", parodi_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Spirals_Tle7_noBnd", spiral_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
        ]:
            sub = df[m]
            if len(sub) < 12:
                continue
            kres = bivariate_kelly_mle(
                np.log10(sub["Rdisk"].values),
                sub[f"{ptag}_log_rc"].values,
                sx_phot=0.04,
                sy_fit=np.minimum(sub[f"{ptag}_e_log_rc"].values, 0.8),
                s_logD=sub["sigma_logD"].values,
                n_boot=400,
                seed=42,
            )
            kelly_results[f"{prof}__{sname}"] = kres

    # Sensitivity of Kelly MLE to assumed photometric error sx_phot in {0.02, 0.04, 0.08}
    kelly_sx_sens = {}
    sub_fid = df[clean_mask & (~df["burk_sps_hit_hi"]) & (~df["burk_sps_hit_lo"])]
    for sxp in [0.02, 0.04, 0.08]:
        kelly_sx_sens[f"sx_phot_{sxp:.2f}"] = bivariate_kelly_mle(
            np.log10(sub_fid["Rdisk"].values), sub_fid["burk_sps_log_rc"].values,
            sx_phot=sxp, sy_fit=np.minimum(sub_fid["burk_sps_e_log_rc"].values, 0.8),
            s_logD=sub_fid["sigma_logD"].values, n_boot=300, seed=42
        )
    # Also test ZERO distance-error covariance (s_logD=0) to isolate exact distance-covariance impact!
    kelly_sx_sens["zero_s_logD_comparison"] = bivariate_kelly_mle(
        np.log10(sub_fid["Rdisk"].values), sub_fid["burk_sps_log_rc"].values,
        sx_phot=0.04, sy_fit=np.minimum(sub_fid["burk_sps_e_log_rc"].values, 0.8),
        s_logD=np.zeros(len(sub_fid)), n_boot=300, seed=42
    )
    out["kelly_mle"] = kelly_results
    out["kelly_sensitivity"] = kelly_sx_sens

    # =========================================================================
    # 4. DISTANCE-INVARIANT ANGULAR RATIO TEST: log10(rc / R_D)
    # =========================================================================
    ang_results = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("pISO_sps", "piso_sps")]:
        sub = df[clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])]
        ratio = sub[f"{ptag}_log_rc"].values - np.log10(sub["Rdisk"].values)
        ang_results[prof] = dict(
            N=int(len(sub)),
            median_log_rc_over_RD=float(np.median(ratio)),
            mean_log_rc_over_RD=float(np.mean(ratio)),
            std_log_rc_over_RD=float(np.std(ratio)),
            iqr_dex=float(np.percentile(ratio, 75) - np.percentile(ratio, 25)),
            # Compare against Donato+04 ratio std (0.16 dex!)
            corr_ratio_vs_logRD=ols_summary(np.log10(sub["Rdisk"].values), ratio),
            corr_ratio_vs_logSB=ols_summary(np.log10(sub["SBdisk"].values), ratio),
            corr_ratio_vs_logMstar=ols_summary(np.log10(sub["Mstar_fid"].values), ratio),
        )
    out["angular_ratio"] = ang_results

    # =========================================================================
    # 5. TOBIT LEFT/RIGHT-CENSORED REGRESSION (ALL CLEAN GALAXIES!)
    # =========================================================================
    tobit_results = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("pISO_sps", "piso_sps"), ("Burkert_fixY", "burk_fixY")]:
        sub = df[clean_mask]
        x = np.log10(sub["Rdisk"].values)
        y = sub[f"{ptag}_log_rc"].values
        sy = np.minimum(sub[f"{ptag}_e_log_rc"].values, 0.5)
        ylo = np.log10(sub["Rmin"].values)
        yhi = np.log10(sub["Rlast"].values)
        clo = sub[f"{ptag}_hit_lo"].values | sub[f"{ptag}_rc_lt_rmin"].values
        chi = sub[f"{ptag}_hit_hi"].values | sub[f"{ptag}_rc_gt_rlast"].values
        tobit_results[f"{prof}__window_Rmin_Rlast"] = tobit_censored_regression(x, y, sy, ylo, yhi, clo, chi)
        # Also grid-boundary-only censoring (all hit_hi/hit_lo at grid edge) & strict edge-only censoring
        clo2 = sub[f"{ptag}_hit_lo"].values
        chi2 = sub[f"{ptag}_hit_hi"].values
        tobit_results[f"{prof}__grid_bounds_only"] = tobit_censored_regression(
            x, y, sy, np.full_like(y, -1.45), np.full_like(y, 1.95), clo2, chi2
        )
        clo3 = y <= -1.45
        chi3 = y >= 1.95
        tobit_results[f"{prof}__grid_edge_only"] = tobit_censored_regression(
            x, y, sy, np.full_like(y, -1.5), np.full_like(y, 2.0), clo3, chi3
        )
    out["tobit_censored"] = tobit_results

    # =========================================================================
    # 6. PARTIAL CORRELATIONS (FIXED Vflat, Mstar, Mbar, Rlast, SBdisk)
    #    INCLUDING OPEN-UPPER-ERROR-BAR SENSITIVITY & CENSORED REGRESSIONS
    # =========================================================================
    part_results = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("pISO_sps", "piso_sps"), ("Burkert_fixY", "burk_fixY")]:
        edge_lo = df[f"{ptag}_log_rc"] <= -1.45
        edge_hi = df[f"{ptag}_log_rc"] >= 1.95
        for sname, m in [
            ("Clean_noBnd_Vflat", clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"]) & (df["Vflat"] > 0)),
            ("Clean_noEdge_Vflat", clean_mask & (~edge_hi) & (~edge_lo) & (df["Vflat"] > 0)),
            ("Clean_all_Vflat", clean_mask & (df["Vflat"] > 0)),
            ("WellConstr_Vflat", clean_mask & (df[f"{ptag}_e_log_rc"] < 0.25) & (~df[f"{ptag}_rc_gt_rlast"]) & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"]) & (df["Vflat"] > 0)),
            ("Clean_noBnd_Vmax", clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Dist_HighPrec_noBnd_Vflat", d_highprec_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"]) & (df["Vflat"] > 0)),
            ("Dist_HighPrec_all_Vflat", d_highprec_mask & (df["Vflat"] > 0)),
        ]:
            sub = df[m]
            x = np.log10(sub["Rdisk"].values)
            y = sub[f"{ptag}_log_rc"].values
            v = np.log10(sub["Vflat"].values if "Vflat" in sname else sub["Vmax"].values)
            ms = np.log10(sub["Mstar_fid"].values)
            mb = np.log10(sub["Mbar_fid"].values)
            rl = np.log10(sub["Rlast"].values)
            sb = np.log10(sub["SBdisk"].values)
            dlog = np.log10(sub["D"].values)
            res_p = {
                "raw": ols_summary(x, y),
                "fixed_V": partial_corr_boot(x, y, v),
                "fixed_Mstar": partial_corr_boot(x, y, ms),
                "fixed_Mbar": partial_corr_boot(x, y, mb),
                "fixed_Rlast": partial_corr_boot(x, y, rl),
                "fixed_D": partial_corr_boot(x, y, dlog),
                "fixed_SBdisk": partial_corr_boot(x, y, sb),
                "fixed_V_Mstar": partial_corr_boot(x, y, np.column_stack([v, ms])),
                "fixed_V_Mbar": partial_corr_boot(x, y, np.column_stack([v, mb])),
                "fixed_V_Rlast": partial_corr_boot(x, y, np.column_stack([v, rl])),
                "fixed_V_Mstar_Rlast": partial_corr_boot(x, y, np.column_stack([v, ms, rl])),
                "fixed_Mbar_Rlast": partial_corr_boot(x, y, np.column_stack([mb, rl])),
            }
            part_results[f"{prof}__{sname}"] = res_p
    out["partial_correlations"] = part_results

    # 6b. Multivariable censored (Tobit) & exact profile-likelihood partial regressions (N=122)
    rc_groups = {g: gdf for g, gdf in mm.groupby("Galaxy")}
    log_rc_grid = np.linspace(-1.5, 2.0, 71)
    cens_part_results = {}
    cens_part_rows = []
    sub_vflat = df[clean_mask & (df["Vflat"] > 0)].reset_index(drop=True)
    xv_all = np.log10(sub_vflat["Rdisk"].values)
    vv_all = np.log10(sub_vflat["Vflat"].values)
    msv_all = np.log10(sub_vflat["Mstar_fid"].values)
    rlv_all = np.log10(sub_vflat["Rlast"].values)
    rminv_all = np.log10(sub_vflat["Rmin"].values)

    for prof, ptag, prof_kind, y_mode in [
        ("Burkert_sps", "burk_sps", "burkert", "sps"),
        ("Burkert_fixY", "burk_fixY", "burkert", "fix"),
        ("pISO_sps", "piso_sps", "piso", "sps"),
    ]:
        yv = sub_vflat[f"{ptag}_log_rc"].values
        syv = np.minimum(sub_vflat[f"{ptag}_e_log_rc"].values, 0.5)
        hlo = sub_vflat[f"{ptag}_hit_lo"].values
        hhi = sub_vflat[f"{ptag}_hit_hi"].values
        elo = yv <= -1.45
        ehi = yv >= 1.95
        gt_rl = sub_vflat[f"{ptag}_rc_gt_rlast"].values
        lt_rm = sub_vflat[f"{ptag}_rc_lt_rmin"].values

        # Precompute exact 1D profile-likelihood curves for the open-upper-bound galaxies
        hit_idx = np.where(hhi)[0]
        pl_curves = {
            int(idx): _compute_profile_curve_1d(
                rc_groups[sub_vflat.iloc[idx]["Galaxy"]],
                bool(sub_vflat.iloc[idx]["has_bul"]),
                profile=prof_kind, y_mode=y_mode, log_rc_grid=log_rc_grid
            )
            for idx in hit_idx
        }

        for cname, Xmat in [
            ("fixed_V_Mstar", np.column_stack([xv_all, vv_all, msv_all])),
            ("fixed_V_Mstar_Rlast", np.column_stack([xv_all, vv_all, msv_all, rlv_all])),
        ]:
            schemes = [
                ("tobit_grid_edge_only", np.full_like(yv, -1.5), np.full_like(yv, 2.0), elo, ehi),
                ("tobit_hithi_at_lo1s", yv + sub_vflat[f"{ptag}_e_log_rc_hi"].values,
                 yv - sub_vflat[f"{ptag}_e_log_rc_lo"].values, hlo, hhi),
                ("tobit_window_Rmin_Rlast", rminv_all, rlv_all, hlo | lt_rm, hhi | gt_rl),
            ]
            for sname, ylo_s, yhi_s, clo_s, chi_s in schemes:
                res_c = multivariable_tobit_regression(Xmat, yv, syv, ylo_s, yhi_s, clo_s, chi_s, n_boot=400, seed=42)
                key = f"{prof}__{cname}__{sname}"
                cens_part_results[key] = res_c
                cens_part_rows.append(dict(
                    profile=prof, conditioning=cname, method=sname,
                    N=res_c["N_total"], N_unc=res_c["N_uncens"],
                    N_rc=res_c["N_right_cens"], N_lc=res_c["N_left_cens"],
                    bx=res_c["bx"], se_bx=res_c["se_bx"],
                    bx_ci_lo=res_c["bx_ci95"][0], bx_ci_hi=res_c["bx_ci95"][1],
                    sigma_int=res_c["sigma_int"], r_part=res_c["r_part"],
                    r_part_ci_lo=res_c["r_part_ci95"][0], r_part_ci_hi=res_c["r_part_ci95"][1],
                    lrt=res_c["lrt"], p_lrt=res_c["p_lrt"],
                ))
            res_ph = profile_likelihood_partial_regression(Xmat, yv, syv, hhi, pl_curves, log_rc_grid)
            key_ph = f"{prof}__{cname}__profile_likelihood_hierarchical"
            cens_part_results[key_ph] = res_ph
            cens_part_rows.append(dict(
                profile=prof, conditioning=cname, method="profile_likelihood_hierarchical",
                N=res_ph["N_total"], N_unc=res_ph["N_interior"],
                N_rc=res_ph["N_hit_hi"], N_lc=0,
                bx=res_ph["bx"], se_bx=res_ph["se_bx_hess"],
                bx_ci_lo=np.nan, bx_ci_hi=np.nan,
                sigma_int=res_ph["sigma_int"], r_part=res_ph["r_part"],
                r_part_ci_lo=np.nan, r_part_ci_hi=np.nan,
                lrt=res_ph["lrt"], p_lrt=res_ph["p_lrt"],
            ))

    out["censored_partial_regression"] = cens_part_results

    # 6c. Joint correlated-distance-error + censored / profile-likelihood partial regressions (N=122)
    #     Deconvolving shared distance scaling: R_D ~ D^1, r_c ~ D^1, M_* ~ D^2, R_last ~ D^1, V_flat ~ D^0.
    sD_vflat = sub_vflat["e_D"].values / (sub_vflat["D"].values * np.log(10.0))
    cens_joint_results = {}
    for prof, ptag, prof_kind, y_mode in [
        ("Burkert_sps", "burk_sps", "burkert", "sps"),
        ("Burkert_fixY", "burk_fixY", "burkert", "fix"),
        ("pISO_sps", "piso_sps", "piso", "sps"),
    ]:
        yv = sub_vflat[f"{ptag}_log_rc"].values
        syv = np.minimum(sub_vflat[f"{ptag}_e_log_rc"].values, 0.5)
        hlo = sub_vflat[f"{ptag}_hit_lo"].values
        hhi = sub_vflat[f"{ptag}_hit_hi"].values
        elo = yv <= -1.45
        ehi = yv >= 1.95
        gt_rl = sub_vflat[f"{ptag}_rc_gt_rlast"].values
        lt_rm = sub_vflat[f"{ptag}_rc_lt_rmin"].values
        hit_idx = np.where(hhi)[0]
        pl_curves = {
            int(idx): _compute_profile_curve_1d(
                rc_groups[sub_vflat.iloc[idx]["Galaxy"]],
                bool(sub_vflat.iloc[idx]["has_bul"]),
                profile=prof_kind, y_mode=y_mode, log_rc_grid=log_rc_grid
            )
            for idx in hit_idx
        }
        for cname, Xmat, avec in [
            ("fixed_V_Mstar", np.column_stack([xv_all, vv_all, msv_all]), np.array([1.0, 0.0, 2.0])),
            ("fixed_V_Mstar_Rlast", np.column_stack([xv_all, vv_all, msv_all, rlv_all]), np.array([1.0, 0.0, 2.0, 1.0])),
        ]:
            schemes = [
                ("tobit_grid_edge_only_joint_dist", np.full_like(yv, -1.5), np.full_like(yv, 2.0), elo, ehi),
                ("tobit_hithi_at_lo1s_joint_dist", yv + sub_vflat[f"{ptag}_e_log_rc_hi"].values,
                 yv - sub_vflat[f"{ptag}_e_log_rc_lo"].values, hlo, hhi),
                ("tobit_window_Rmin_Rlast_joint_dist", rminv_all, rlv_all, hlo | lt_rm, hhi | gt_rl),
            ]
            for sname, ylo_s, yhi_s, clo_s, chi_s in schemes:
                res_j = joint_dist_tobit_regression(Xmat, yv, syv, ylo_s, yhi_s, clo_s, chi_s, sD_vflat, avec)
                cens_joint_results[f"{prof}__{cname}__{sname}"] = res_j
                cens_part_rows.append(dict(
                    profile=prof, conditioning=cname, method=sname,
                    N=res_j["N_total"], N_unc=res_j["N_uncens"],
                    N_rc=res_j["N_right_cens"], N_lc=res_j["N_left_cens"],
                    bx=res_j["bx"], se_bx=res_j["se_bx_hess"],
                    bx_ci_lo=np.nan, bx_ci_hi=np.nan,
                    sigma_int=res_j["sigma_int"], r_part=res_j["r_part"],
                    r_part_ci_lo=np.nan, r_part_ci_hi=np.nan,
                    lrt=res_j["lrt"], p_lrt=res_j["p_lrt"],
                ))
            res_phj = profile_likelihood_partial_regression_joint_dist(
                Xmat, yv, syv, hhi, pl_curves, log_rc_grid, sD_vflat, avec
            )
            cens_joint_results[f"{prof}__{cname}__profile_likelihood_hierarchical_joint_dist"] = res_phj
            cens_part_rows.append(dict(
                profile=prof, conditioning=cname, method="profile_likelihood_hierarchical_joint_dist",
                N=res_phj["N_total"], N_unc=res_phj["N_interior"],
                N_rc=res_phj["N_hit_hi"], N_lc=0,
                bx=res_phj["bx"], se_bx=res_phj["se_bx_hess"],
                bx_ci_lo=np.nan, bx_ci_hi=np.nan,
                sigma_int=res_phj["sigma_int"], r_part=res_phj["r_part"],
                r_part_ci_lo=np.nan, r_part_ci_hi=np.nan,
                lrt=res_phj["lrt"], p_lrt=res_phj["p_lrt"],
            ))

    out["censored_partial_regression_joint_dist"] = cens_joint_results
    pd.DataFrame(cens_part_rows).to_csv(os.path.join(res_dir, "censored_partial_regression.csv"), index=False)

    # =========================================================================
    # 7. STRATIFICATION BY MASS BIN & HSB / LSB (Testing Question 2 Regime!)
    # =========================================================================
    strat_rows = []
    sub_all = df[clean_mask & (~df["burk_sps_hit_hi"]) & (~df["burk_sps_hit_lo"])].copy()
    sub_all["logMstar"] = np.log10(sub_all["Mstar_fid"])
    sub_all["dchi2_nfw_burk"] = sub_all["nfw_lcdm_chi2"] - sub_all["burk_sps_chi2"]
    sub_all["dchi2_nfwflat_burk"] = sub_all["nfw_flat_chi2"] - sub_all["burk_sps_chi2"]
    sub_all["dchi2_dc14_burk"] = sub_all["dc14_lcdm_chi2"] - sub_all["burk_sps_chi2"]
    sub_all["log_Sigma0_burk"] = sub_all["burk_sps_log_rho0"] + sub_all["burk_sps_log_rc"] + 3.0  # Msun/pc^2

    med_sb = float(np.median(sub_all["SBdisk"]))
    strata = [
        ("All_Clean_noBnd", np.ones(len(sub_all), dtype=bool)),
        ("LowMass_logMstar_lt_8p5", sub_all["logMstar"] < 8.5),
        ("IntMass_8p5_to_10p0", (sub_all["logMstar"] >= 8.5) & (sub_all["logMstar"] < 10.0)),
        ("HighMass_logMstar_ge_10p0", sub_all["logMstar"] >= 10.0),
        ("HighMass_logMstar_ge_10p3", sub_all["logMstar"] >= 10.3),
        ("HSB_mu0_lt_19p63", sub_all["mu0_36"] < 19.63),
        ("LSB_mu0_ge_19p63", sub_all["mu0_36"] >= 19.63),
        ("HSB_SB_gt_median", sub_all["SBdisk"] > med_sb),
        ("LSB_SB_le_median", sub_all["SBdisk"] <= med_sb),
        ("Massive_HSB", (sub_all["logMstar"] >= 10.0) & (sub_all["mu0_36"] < 19.63)),
        ("Massive_LSB", (sub_all["logMstar"] >= 9.0) & (sub_all["mu0_36"] >= 19.63)),
        ("Dwarf_LSB", (sub_all["logMstar"] < 9.0) & (sub_all["mu0_36"] >= 19.63)),
        ("Dwarf_HSB", (sub_all["logMstar"] < 9.0) & (sub_all["mu0_36"] < 19.63)),
    ]
    for sname, m in strata:
        s = sub_all[m]
        st_b = ols_summary(np.log10(s["Rdisk"]), s["burk_sps_log_rc"])
        st_p = ols_summary(np.log10(s["Rdisk"]), s["piso_sps_log_rc"])
        row = dict(
            stratum=sname,
            N=int(len(s)),
            burk_r=st_b["r"], burk_rho=st_b["rho"], burk_slope=st_b["slope"], burk_se=st_b["se_slope"],
            burk_int=st_b["intercept"], burk_rms=st_b["rms"],
            piso_r=st_p["r"], piso_slope=st_p["slope"], piso_rms=st_p["rms"],
            med_log_rc_over_RD=float(np.median(s["burk_sps_log_rc"] - np.log10(s["Rdisk"]))),
            std_log_rc_over_RD=float(np.std(s["burk_sps_log_rc"] - np.log10(s["Rdisk"]))),
            med_log_Sigma0=float(np.median(s["log_Sigma0_burk"])),
            std_log_Sigma0=float(np.std(s["log_Sigma0_burk"])),
            frac_prefer_burk_over_nfwLCDM_dchi4=float(np.mean(s["dchi2_nfw_burk"] > 4.0)),
            frac_prefer_burk_over_nfwFlat_dchi4=float(np.mean(s["dchi2_nfwflat_burk"] > 4.0)),
            frac_prefer_burk_over_dc14_dchi4=float(np.mean(s["dchi2_dc14_burk"] > 4.0)),
            med_dchi2_nfwLCDM_burk=float(np.median(s["dchi2_nfw_burk"])),
            med_chi2red_burk=float(np.median(s["burk_sps_chi2_red"])),
            med_chi2red_nfwLCDM=float(np.median(s["nfw_lcdm_chi2_red"])),
            med_chi2red_dc14=float(np.median(s["dc14_lcdm_chi2_red"])),
        )
        strat_rows.append(row)
    strat_df = pd.DataFrame(strat_rows)
    strat_df.to_csv(os.path.join(res_dir, "sparc_stratified_analysis.csv"), index=False)

    # 7b. Structural diagnostics: Reff vs Rdisk, LSB mass quantiles, and SPARC Delta(LSB-HSB) bootstrap SEs
    clean_df = df[clean_mask].copy()
    lsb_clean = clean_df[clean_df["mu0_36"] >= 19.63]
    hsb_clean = clean_df[clean_df["mu0_36"] < 19.63]
    rng_s = np.random.default_rng(42)
    delta_lsb_hsb_boot = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("Burkert_fixY", "burk_fixY")]:
        sb_sub = clean_df[(~clean_df[f"{ptag}_hit_lo"]) & (~clean_df[f"{ptag}_hit_hi"])]
        rat = sb_sub[f"{ptag}_log_rc"].values - np.log10(sb_sub["Rdisk"].values)
        is_lsb = sb_sub["mu0_36"].values >= 19.63
        obs_diff = float(np.median(rat[is_lsb]) - np.median(rat[~is_lsb]))
        bdiffs = []
        for _ in range(2000):
            ii = rng_s.integers(0, len(sb_sub), len(sb_sub))
            ri, li = rat[ii], is_lsb[ii]
            if np.any(li) and np.any(~li):
                bdiffs.append(float(np.median(ri[li]) - np.median(ri[~li])))
        delta_lsb_hsb_boot[prof] = dict(
            N=int(len(sb_sub)),
            N_LSB=int(np.sum(is_lsb)),
            med_HSB=float(np.median(rat[~is_lsb])),
            med_LSB=float(np.median(rat[is_lsb])),
            delta_LSB_minus_HSB=obs_diff,
            se_boot=float(np.std(bdiffs)),
            ci95=[float(np.percentile(bdiffs, 2.5)), float(np.percentile(bdiffs, 97.5))],
        )
    out["structural_diagnostics"] = dict(
        Reff_vs_Rdisk_clean=ols_summary(np.log10(clean_df["Rdisk"]), np.log10(clean_df["Reff"])),
        med_Reff_over_Rdisk_clean=float(np.median(clean_df["Reff"] / clean_df["Rdisk"])),
        med_Reff_over_Rdisk_HSB=float(np.median(hsb_clean["Reff"] / hsb_clean["Rdisk"])),
        med_Reff_over_Rdisk_LSB=float(np.median(lsb_clean["Reff"] / lsb_clean["Rdisk"])),
        LSB_logMstar_quantiles=dict(
            N=int(len(lsb_clean)),
            min=float(np.min(np.log10(lsb_clean["Mstar_fid"]))),
            p16=float(np.percentile(np.log10(lsb_clean["Mstar_fid"]), 16)),
            median=float(np.median(np.log10(lsb_clean["Mstar_fid"]))),
            p84=float(np.percentile(np.log10(lsb_clean["Mstar_fid"]), 84)),
            max=float(np.max(np.log10(lsb_clean["Mstar_fid"]))),
        ),
        delta_LSB_HSB_log_rc_RD=delta_lsb_hsb_boot,
    )

    # =========================================================================
    # 8. coreNFW PRIOR-ANCHORING BIAS COMPARISON
    # =========================================================================
    cnfw_sub = df[clean_mask]
    cnfw_comp = {
        "free_rc_MAP_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_free_log_rc_map"]),
        "free_rc_Med_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_free_log_rc_med"]),
        "etaReff_MAP_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_eta_log_rc_map"]),
        "etaReff_Med_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_eta_log_rc_med"]),
        "free_rc_Med_vs_Reff": ols_summary(np.log10(cnfw_sub["Reff"]), cnfw_sub["cnfw_free_log_rc_med"]),
        "etaReff_Med_vs_Reff": ols_summary(np.log10(cnfw_sub["Reff"]), cnfw_sub["cnfw_eta_log_rc_med"]),
        "delta_chi2_median": float(np.median(cnfw_sub["cnfw_eta_chi2"] - cnfw_sub["cnfw_free_chi2"])),
        # Also restricted to weakly-constrained galaxies (e_log_rc_free > 0.35) vs well-constrained
        "weakly_constr_free_Med": ols_summary(
            np.log10(cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["Rdisk"]),
            cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["cnfw_free_log_rc_med"]
        ),
        "weakly_constr_eta_Med": ols_summary(
            np.log10(cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["Rdisk"]),
            cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["cnfw_eta_log_rc_med"]
        ),
    }
    out["corenfw_prior_anchoring"] = cnfw_comp

    # =========================================================================
    # 9. PARODI (2018/2021) DECOMPOSITION — WHY T>=8 GAVE "NO CORRELATION"
    # =========================================================================
    par_pub = pd.read_csv(os.path.join(data_dir, "parodi2021_tableB2.csv")).merge(
        df[["Galaxy", "Rdisk", "Rlast", "Q", "Inc", "burk_sps_log_rc", "burk_sps_e_log_rc",
            "burk_sps_rc_gt_rlast", "burk_sps_hit_hi", "burk_sps_hit_lo", "burk_freeY_log_rc", "piso_sps_log_rc"]],
        on="Galaxy", how="inner"
    )
    par_pub_in = par_pub[par_pub["r0_b"] <= par_pub["Rlast"]]
    par_df = df[parodi_mask]
    par_wc = par_df[(par_df["burk_sps_e_log_rc"] < 0.25) & (~par_df["burk_sps_rc_gt_rlast"]) & (~par_df["burk_sps_hit_hi"])]
    par_clean = par_df[(par_df["Q"] <= 2) & (par_df["Inc"] >= 30.0) & (~par_df["burk_sps_hit_hi"]) & (~par_df["burk_sps_hit_lo"])]
    out["parodi_reconciliation"] = {
        "Parodi_published_Burk_linear": ols_summary(par_pub["Rdisk"], par_pub["r0_b"]),
        "Parodi_published_pISO_linear": ols_summary(par_pub["Rdisk"], par_pub["r0_p"]),
        "Parodi_published_Burk_loglog": ols_summary(np.log10(par_pub["Rdisk"]), np.log10(par_pub["r0_b"])),
        "Parodi_published_pISO_loglog": ols_summary(np.log10(par_pub["Rdisk"]), np.log10(par_pub["r0_p"])),
        "Parodi_published_Burk_inRlast_loglog": ols_summary(np.log10(par_pub_in["Rdisk"]), np.log10(par_pub_in["r0_b"])),
        "Parodi_published_frac_r0_gt_Rlast": float(np.mean(par_pub["r0_b"] > par_pub["Rlast"])),
        "Parodi_all79_Burk_sps": ols_summary(np.log10(par_df["Rdisk"]), par_df["burk_sps_log_rc"]),
        "Parodi_all79_Burk_freeY": ols_summary(np.log10(par_df["Rdisk"]), par_df["burk_freeY_log_rc"]),
        "Parodi_all79_pISO_sps": ols_summary(np.log10(par_df["Rdisk"]), par_df["piso_sps_log_rc"]),
        "Parodi_clean_noBnd_Burk_sps": ols_summary(np.log10(par_clean["Rdisk"]), par_clean["burk_sps_log_rc"]),
        "Parodi_wellconstr_Burk_sps": ols_summary(np.log10(par_wc["Rdisk"]), par_wc["burk_sps_log_rc"]),
        "Parodi_std_logRD": float(np.std(np.log10(par_df["Rdisk"]))),
        "FullClean_std_logRD": float(np.std(np.log10(df[clean_mask]["Rdisk"]))),
        "Parodi_frac_rc_gt_Rlast": float(np.mean(par_df["burk_sps_rc_gt_rlast"])),
        "Spirals_frac_rc_gt_Rlast": float(np.mean(df[spiral_mask]["burk_sps_rc_gt_rlast"])),
    }

    with open(os.path.join(res_dir, "intrinsic_analysis_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Print key highlights
    print("=== DONATO+2004 14-GALAXY OVERLAP AUDIT ===")
    for k, v in don_audit.items():
        print(f"  {k:34s}: N={v['N']:2d} r={v['r']:+.3f} b={v['slope']:+.2f}+/-{v['se_slope']:.2f} a={v['intercept']:+.2f} rms={v['rms']:.3f}")

    print("\n=== CORRELATED-ERROR KELLY MLE (VARIANCE-COVARIANCE BUDGET) ===")
    for k, v in kelly_results.items():
        print(f"  {k:38s}: N={v['N']:3d} b_int={v['beta_int']:+.2f}+/-{v['se_beta']:.2f} "
              f"sig_int={v['sigma_int']:.3f}+/-{v['se_sigma_int']:.3f} r_int={v['r_int']:+.3f}+/-{v['se_r_int']:.3f} "
              f"f_covD={v['frac_cov_dist']*100:4.1f}% f_fit={v['frac_vary_fit_err']*100:4.1f}%")

    print("\n=== coreNFW PRIOR ANCHORING BIAS ===")
    for k, v in cnfw_comp.items():
        if isinstance(v, dict):
            print(f"  {k:28s}: N={v['N']:3d} r={v['r']:+.3f} rho={v['rho']:+.3f} b={v['slope']:+.2f}+/-{v['se_slope']:.2f} rms={v['rms']:.3f}")

    print("\n=== PARTIAL CORRELATIONS (Burkert_sps Clean_noBnd_Vflat) ===")
    pc = part_results["Burkert_sps__Clean_noBnd_Vflat"]
    for k, v in pc.items():
        if k == "raw":
            print(f"  {k:24s}: N={v['N']:3d} r={v['r']:+.3f} (p={v['p_r']:.2e}) rho={v['rho']:+.3f}")
        else:
            print(f"  {k:24s}: N={v['N']:3d} r={v['r']:+.3f} [{v['r_ci95'][0]:+.2f},{v['r_ci95'][1]:+.2f}] (p={v['p_r']:.2e}) "
                  f"rho={v['rho']:+.3f} bx={v['slope_x']:+.2f}+/-{v['se_slope_x']:.2f}")

    print("\n=== BOUNDARY SENSITIVITY & CENSORED PARTIAL REGRESSION (Burkert_sps, N=122) ===")
    for sn in ["Clean_noBnd_Vflat", "Clean_noEdge_Vflat", "Clean_all_Vflat"]:
        p1 = part_results[f"Burkert_sps__{sn}"]["fixed_V_Mstar"]
        p2 = part_results[f"Burkert_sps__{sn}"]["fixed_V_Mstar_Rlast"]
        print(f"  OLS {sn:20s}: N={p1['N']:3d} | r(V,M*)={p1['r']:+.3f} (p={p1['p_r']:.3g}) | r(V,M*,Rlast)={p2['r']:+.3f} (p={p2['p_r']:.3g})")
    for row in cens_part_rows:
        if row["profile"] == "Burkert_sps":
            print(f"  Cens [{row['conditioning']:19s} | {row['method']:31s}]: "
                  f"bx={row['bx']:+.3f}+/-{row['se_bx']:.3f} r_part={row['r_part']:+.3f} p_LRT={row['p_lrt']:.3g}")

    print("\n=== MASS & HSB/LSB STRATIFICATION ===")
    print(strat_df[["stratum", "N", "burk_r", "burk_slope", "burk_rms", "med_log_rc_over_RD",
                    "frac_prefer_burk_over_nfwLCDM_dchi4", "med_chi2red_burk", "med_chi2red_nfwLCDM", "med_chi2red_dc14"]].to_string(index=False))


if __name__ == "__main__":
    main()
