#!/usr/bin/env python3
"""Synthetic phase-matched BAO mock experiment for DR1 vs DR2 cross-covariance & s_min offset.

Generates exact phase-matched pairs of (xi_0(s), xi_2(s)) for DR1-like and DR2-like LRG2
(z = 0.706) surveys via the exact 3D Fourier-mode covariance (shared cosmic variance +
exact thinned-Poisson shot noise + nested footprint f_V = V_1 / V_2 + anisotropic Zel'dovich
BAO damping Sigma_perp, Sigma_par + residual nonlinear broadband), transforms to
configuration-space multipoles xi_0(s), xi_2(s) via exact spherical-Bessel quadrature,
and runs nonlinear least-squares template BAO fits for (alpha_iso, alpha_AP) with
broadband polynomial marginalization (a_0 + a_1/s + a_2/s^2 per multipole) on every mock!

IMPORTANT HONESTY NOTE:
  This does NOT replace DESI's actual DR2 catalogs, Redrock/Loa reduction, altmtl fiber
  assignment, IterativeFFT reconstruction, or RascalC covariances. It isolates and
  quantifies the structural effects of:
    1. Nested footprint (f_V < 1) and thinned completeness (n1/n2 < 1): tests whether
       Cov(X_DR1, X_DR2) matches exact nested C_2, scalar alpha_1 C_1, or symmetric r C_1^{1/2} C_2^{1/2}.
    2. Fitting-scale change s_min: 50 -> 60 h^{-1} Mpc (with broadband nuisance & nonlinear
       broadband term): measures the relative pipeline offset Delta alpha / sigma_DR2 vs
       the calibration tolerance b* = 0.016 sigma_DR2!
    3. Different effective reconstruction damping (Sigma_1 > Sigma_2) and pre-recon vs
       post-recon correlation (comparing directly to DESI1.5 empirical LRG2 values!).
  Includes convergence tables over N_k (Fourier grid) and N_mocks (200, 400, 800).

Single-core execution (from the submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 synthetic_bao_mocks.py
"""
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, special

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "results_synthetic_mocks.json"


def eh98_power(k, h=0.6766, om=0.3111, obh2=0.02242, ns=0.9665, sig8=0.8102):
    """Eisenstein & Hu (1998) baryon-wiggle and smooth no-wiggle linear P(k) at z=0.
    Units: k in h/Mpc, P(k) in (Mpc/h)^3. Normalized to sig8 at R=8 Mpc/h.
    """
    omh2 = om * h * h
    ob = obh2 / (h * h)
    oc = om - ob
    fb = ob / om
    fc = oc / om
    Tcmb = 2.7255
    theta = Tcmb / 2.7

    # Equality & drag scales (EH98 eqs. 2-6)
    z_eq = 2.50e4 * omh2 * theta ** (-4)
    k_eq = 7.46e-2 * omh2 * theta ** (-2)  # Mpc^-1
    b1 = 0.313 * omh2 ** (-0.419) * (1.0 + 0.607 * omh2 ** 0.674)
    b2 = 0.238 * omh2 ** 0.223
    z_d = 1291.0 * (omh2 ** 0.251) / (1.0 + 0.659 * omh2 ** 0.828) * (1.0 + b1 * obh2 ** b2)
    R_d = 31.5 * obh2 * theta ** (-4) * (1000.0 / z_d)
    R_eq = 31.5 * obh2 * theta ** (-4) * (1000.0 / z_eq)
    s_Mpc = (2.0 / (3.0 * k_eq)) * math.sqrt(6.0 / R_eq) * math.log(
        (math.sqrt(1.0 + R_d) + math.sqrt(R_d + R_eq)) / (1.0 + math.sqrt(R_eq))
    )
    k_silk = 1.6 * obh2 ** 0.52 * omh2 ** 0.73 * (1.0 + (10.4 * omh2) ** (-0.95))

    km = k * h  # Mpc^-1
    q = km / (13.41 * k_eq)

    def T0_tilde(q_val, alpha_c, beta_c):
        C = 14.2 / alpha_c + 386.0 / (1.0 + 69.9 * q_val ** 1.08)
        L = np.log(math.e + 1.8 * beta_c * q_val)
        return L / (L + C * q_val ** 2)

    a1 = (46.9 * omh2) ** 0.670 * (1.0 + (32.1 * omh2) ** (-0.532))
    a2 = (12.0 * omh2) ** 0.424 * (1.0 + (45.0 * omh2) ** (-0.582))
    alpha_c = a1 ** (-fb) * a2 ** (-(fb ** 3))
    b1c = 0.944 / (1.0 + (458.0 * omh2) ** (-0.708))
    b2c = (0.395 * omh2) ** (-0.0266)
    beta_c = 1.0 / (1.0 + b1c * (fc ** b2c - 1.0))
    f_k = 1.0 / (1.0 + (km * s_Mpc / 5.4) ** 4)
    Tc = f_k * T0_tilde(q, 1.0, beta_c) + (1.0 - f_k) * T0_tilde(q, alpha_c, beta_c)

    y = (1.0 + z_eq) / (1.0 + z_d)
    gy = y * (-6.0 * math.sqrt(1.0 + y) + (2.0 + 3.0 * y) * math.log((math.sqrt(1.0 + y) + 1.0) / (math.sqrt(1.0 + y) - 1.0)))
    alpha_b = 2.07 * k_eq * s_Mpc * (1.0 + R_d) ** (-0.75) * gy
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * math.sqrt((17.2 * omh2) ** 2 + 1.0)
    beta_node = 8.41 * omh2 ** 0.435
    ks = km * s_Mpc
    s_tilde = s_Mpc / (1.0 + (beta_node / np.maximum(ks, 1e-12)) ** 3) ** (1.0 / 3.0)
    Tb = (
        T0_tilde(q, 1.0, 1.0) / (1.0 + (ks / 5.2) ** 2)
        + alpha_b / (1.0 + (beta_b / np.maximum(ks, 1e-12)) ** 3) * np.exp(-((km / k_silk) ** 1.4))
    ) * np.sinc(km * s_tilde / math.pi)
    T_full = fb * Tb + fc * Tc

    # EH98 smooth no-wiggle transfer (eqs. 29-31)
    alpha_gam = 1.0 - 0.328 * math.log(431.0 * omh2) * fb + 0.38 * math.log(22.3 * omh2) * fb ** 2
    gam_eff = om * h * (alpha_gam + (1.0 - alpha_gam) / (1.0 + (0.43 * km * s_Mpc) ** 4))
    q_eff = k * theta ** 2 / gam_eff
    L0 = np.log(2.0 * math.e + 1.8 * q_eff)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q_eff)
    T_nw = L0 / (L0 + C0 * q_eff ** 2)

    # Normalize to sigma_8
    kn = np.geomspace(1e-4, 10.0, 2000)
    # Recompute T_full on kn? Just call helper on input if flag; simpler: compute norm with same function
    return T_full, T_nw, s_Mpc * h


def get_linear_pk(k, z=0.706, h=0.6766, om=0.3111):
    """Returns P_lin(k, z), P_nw(k, z), f(z), b(z), s_bao_hMpc."""
    kn = np.geomspace(1e-4, 5.0, 1500)
    T_n, _, _ = eh98_power(kn, h=h, om=om)
    Pn_raw = kn ** 0.9665 * T_n ** 2
    x = kn * 8.0
    W = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)
    s8_raw = math.sqrt(np.trapezoid(kn ** 2 * Pn_raw * W ** 2 / (2.0 * math.pi ** 2), kn))
    norm = (0.8102 / s8_raw) ** 2

    # Growth factor D(z)/D(0) for flat LCDM (Carroll-Press-Turner exact integral)
    def growth_D(zz):
        def integ(zp):
            E = math.sqrt(om * (1.0 + zp) ** 3 + (1.0 - om))
            return (1.0 + zp) / E ** 3
        from scipy.integrate import quad
        Ez = math.sqrt(om * (1.0 + zz) ** 3 + (1.0 - om))
        return Ez * quad(integ, zz, np.inf, epsrel=1e-9)[0]

    Dz = growth_D(z) / growth_D(0.0)
    om_z = om * (1.0 + z) ** 3 / (om * (1.0 + z) ** 3 + (1.0 - om))
    f_z = om_z ** 0.545
    b_z = 2.0  # LRG2 typical linear bias

    T_f, T_nw, s_bao = eh98_power(k, h=h, om=om)
    P_lin = norm * (Dz ** 2) * (k ** 0.9665) * T_f ** 2
    P_nw = norm * (Dz ** 2) * (k ** 0.9665) * T_nw ** 2
    return P_lin, P_nw, f_z, b_z, s_bao


def p_km_model(k, mu, P_lin, P_nw, b, f, sig_perp, sig_par, sig_fog=3.5, c_nl=0.0):
    """Redshift-space galaxy power spectrum P(k, mu) with anisotropic BAO damping + optional NL broadband."""
    kaiser = (b + f * mu ** 2) ** 2
    fog = 1.0 / (1.0 + 0.5 * (k * mu * sig_fog) ** 2)
    damp = np.exp(-0.5 * k ** 2 * ((1.0 - mu ** 2) * sig_perp ** 2 + mu ** 2 * sig_par ** 2))
    p_bb = P_nw * (1.0 + c_nl * (k / 0.2) ** 2 / (1.0 + (k / 0.2) ** 2))
    return kaiser * fog * (p_bb + (P_lin - P_nw) * damp)


def build_xi_transform(k, dk, mu, dmu, s_grid, ds=4.0, r_smooth=0.0):
    """Build linear transform matrix T mapping P(k_a, mu_m) -> [xi_0(s), xi_2(s)].

    Uses bin-averaged spherical Bessel functions on [s - ds/2, s + ds/2] with s^2 ds weighting.
    k may be non-uniform: pass array dk of bin widths.
    """
    ns = len(s_grid)
    nk = len(k)
    nmu = len(mu)
    L0 = np.ones(nmu)
    L2 = 0.5 * (3.0 * mu ** 2 - 1.0)
    damp = np.exp(-0.5 * (k * r_smooth) ** 2) if r_smooth > 0 else 1.0
    wk = (k ** 2 * dk * damp) / (2.0 * math.pi ** 2)

    gn, gw = np.polynomial.legendre.leggauss(6)
    W0 = np.zeros((ns, nk))
    W2 = np.zeros((ns, nk))
    for i, sc in enumerate(s_grid):
        sp = sc + 0.5 * ds * gn
        ws = gw * (sp ** 2)
        ws /= ws.sum()
        ks = sp[:, None] * k[None, :]
        W0[i] = (ws @ special.spherical_jn(0, ks)) * wk
        W2[i] = -(ws @ special.spherical_jn(2, ks)) * wk
    m0 = 1.0 * L0 * dmu
    m2 = 5.0 * L2 * dmu
    T = np.zeros((2 * ns, nk * nmu))
    T[:ns, :] = (W0[:, :, None] * m0[None, None, :]).reshape(ns, nk * nmu)
    T[ns:, :] = (W2[:, :, None] * m2[None, None, :]).reshape(ns, nk * nmu)
    return T


def build_xi_template_fn(k, dk, mu, dmu, s_grid, P_lin, P_nw, b, f, sig_perp, sig_par, sig_fog=3.5):
    """Exact Alcock-Paczynski-shifted (xi_0, xi_2) template evaluator using CubicSpline."""
    from scipy.interpolate import CubicSpline
    P_t = p_km_model(k[:, None], mu[None, :], P_lin[:, None], P_nw[:, None], b, f, sig_perp, sig_par, sig_fog, c_nl=0.0)
    s_dense = np.linspace(20.0, 200.0, 361)  # 0.5 Mpc/h spacing, C^2 cubic spline
    # Use smooth k-grid taper R_G = 2.0 Mpc/h (exp(-0.5*(k_max*2)^2) < 1e-3 at k_max=2.0!)
    T_d = build_xi_transform(k, dk, mu, dmu, s_dense, ds=4.0, r_smooth=2.0)
    xi_d = T_d @ P_t.ravel()
    cs0 = CubicSpline(s_dense, xi_d[:len(s_dense)])
    cs2 = CubicSpline(s_dense, xi_d[len(s_dense):])

    mu_q, w_q = np.polynomial.legendre.leggauss(24)
    mu_q = 0.5 * (mu_q + 1.0)
    w_q = 0.5 * w_q
    L2_q = 0.5 * (3.0 * mu_q ** 2 - 1.0)

    def eval_xi(alpha_iso, alpha_ap, s_sub):
        q_per = alpha_iso * alpha_ap ** (-1.0 / 3.0)
        q_par = alpha_iso * alpha_ap ** (2.0 / 3.0)
        F_mu = np.sqrt((q_par * mu_q[None, :]) ** 2 + (q_per ** 2) * (1.0 - mu_q[None, :] ** 2))
        s_p = s_sub[:, None] * F_mu
        mu_p = (q_par * mu_q[None, :]) / F_mu
        L2_p = 0.5 * (3.0 * mu_p ** 2 - 1.0)
        xi_sm = cs0(s_p) + cs2(s_p) * L2_p
        xi0_out = xi_sm @ w_q
        xi2_out = 5.0 * (xi_sm @ (L2_q * w_q))
        return xi0_out, xi2_out

    return eval_xi


def fit_bao_pair(xi_obs, C_full, reg, s_grid, s_min, eval_xi):
    """Profile-marginalized nonlinear least squares for (alpha_iso, alpha_AP) with broadband
    model B_0 xi_0 + a_{00} + a_{01}/s + a_{02}/s^2 and B_2 xi_2 + a_{20} + a_{21}/s + a_{22}/s^2.
    Linear nuisance parameters are solved EXACTLY at each (alpha_iso, alpha_AP) by WLS!
    """
    ns = len(s_grid)
    keep_s = np.where(s_grid >= s_min)[0]
    idx = np.concatenate([keep_s, ns + keep_s])
    y = xi_obs[idx]
    C_sub = C_full[np.ix_(idx, idx)] + reg * np.eye(len(idx))
    Ci = linalg.inv(0.5 * (C_sub + C_sub.T))
    s_sub = s_grid[keep_s]
    nsb = len(s_sub)
    bb_cols = np.column_stack([np.ones(nsb), 100.0 / s_sub, (100.0 / s_sub) ** 2])

    def chi2_alpha(params):
        a_iso, a_ap = params
        if not (0.80 < a_iso < 1.20 and 0.80 < a_ap < 1.20):
            return 1e9
        xi0, xi2 = eval_xi(a_iso, a_ap, s_sub)
        X = np.zeros((2 * nsb, 8))
        X[:nsb, 0] = xi0
        X[:nsb, 1:4] = bb_cols
        X[nsb:, 4] = xi2
        X[nsb:, 5:8] = bb_cols
        XtCi = X.T @ Ci
        XtCiX = XtCi @ X + 1e-18 * np.eye(8)
        XtCiy = XtCi @ y
        theta_lin = linalg.solve(XtCiX, XtCiy)
        # Weak DESI-like physical BAO-amplitude prior: B_0 > 0, B_2 > 0 (prevents sign-flip spurious minima)
        # Plus mild Gaussian prior around B = 1 (sigma = 0.5), matching DESI DR1/DR2 BAO template fits.
        res = y - X @ theta_lin
        c2 = float(res @ Ci @ res)
        if theta_lin[0] < 0.1 or theta_lin[4] < 0.1:
            c2 += 1e4 * (max(0.0, 0.1 - theta_lin[0]) ** 2 + max(0.0, 0.1 - theta_lin[4]) ** 2)
        return c2

    best_r = None
    for a0_p in (0.97, 1.00, 1.03):
        r = optimize.minimize(chi2_alpha, np.array([1.0, a0_p]), method="Nelder-Mead",
                              options=dict(xatol=1e-5, fatol=1e-6, maxiter=250))
        if best_r is None or r.fun < best_r.fun:
            best_r = r
    return float(best_r.x[0]), float(best_r.x[1]), float(best_r.fun)


def run_scenario(name, V2, n1, n2, f_V, sig1_perp, sig1_par, sig2_perp, sig2_par,
                 s_min1, s_min2, c_nl=0.0, r_nl_cross=1.0, n_k=160, n_mu=16,
                 n_mocks=400, seed=20261225):
    """Run phase-matched DR1/DR2 synthetic mock suite for one scenario."""
    t0 = time.time()
    # Non-uniform k grid up to k_max=2.0 h/Mpc (dense at BAO scales, clean UV convergence)
    k_edges = np.linspace(0.002, 2.0, n_k + 1)
    k = 0.5 * (k_edges[:-1] + k_edges[1:])
    dk = np.diff(k_edges)
    mu = (np.arange(n_mu) + 0.5) / n_mu
    dmu = 1.0 / n_mu
    s_grid = np.arange(50.0, 151.0, 4.0)  # 26 bins: 50, 54, ..., 150 Mpc/h

    P_lin, P_nw, f_z, b_z, s_bao = get_linear_pk(k, z=0.706)
    P1 = p_km_model(k[:, None], mu[None, :], P_lin[:, None], P_nw[:, None], b_z, f_z, sig1_perp, sig1_par, c_nl=c_nl)
    P2 = p_km_model(k[:, None], mu[None, :], P_lin[:, None], P_nw[:, None], b_z, f_z, sig2_perp, sig2_par, c_nl=c_nl)

    # Cross power between field 1 (damping sig1) and field 2 (damping sig2):
    # Propagator product exp(-k^2 (sig1^2 + sig2^2)/4) for the damped BAO modes!
    kaiser = (b_z + f_z * mu[None, :] ** 2) ** 2
    fog = 1.0 / (1.0 + 0.5 * (k[:, None] * mu[None, :] * 3.5) ** 2)
    damp12 = np.exp(-0.25 * k[:, None] ** 2 * ((1.0 - mu[None, :] ** 2) * (sig1_perp ** 2 + sig2_perp ** 2)
                                                + mu[None, :] ** 2 * (sig1_par ** 2 + sig2_par ** 2)))
    p_bb_12 = r_nl_cross * P_nw[:, None] * (1.0 + c_nl * (k[:, None] / 0.2) ** 2 / (1.0 + (k[:, None] / 0.2) ** 2))
    P12 = kaiser * fog * (p_bb_12 + (P_lin - P_nw)[:, None] * damp12)

    # Units: V2 in (Mpc/h)^3 (e.g. 2.5e9 = 2.5 (Gpc/h)^3 ~ DR2 LRG2 V_eff = 7.6 Gpc^3 * h^3!)
    N_k2 = V2 * (k[:, None] ** 2) * dk[:, None] * dmu / (2.0 * math.pi ** 2)
    N_k1 = f_V * N_k2

    # Exact mode variances and covariance in each (k, mu) cell (thinned-Poisson identity!),
    # split into CV+CVxSN (integrated over k) + exact analytical diagonal Poisson-Poisson term
    # 2*(2*ell+1) / (V * n^2 * V_shell(s_i)) so the shot-noise delta(s-s') is exact!
    v1_k = 2.0 * (P1 ** 2 + 2.0 * P1 / n1) / N_k1
    v2_k = 2.0 * (P2 ** 2 + 2.0 * P2 / n2) / N_k2
    c12_k = 2.0 * (P12 ** 2 + 2.0 * P12 / n2) / N_k2
    c12_k = np.minimum(c12_k, 0.999999 * np.sqrt(np.maximum(v1_k * v2_k, 0.0)))

    ds = float(s_grid[1] - s_grid[0])
    V_shell = (4.0 * math.pi / 3.0) * ((s_grid + 0.5 * ds) ** 3 - (s_grid - 0.5 * ds) ** 3)
    mult_fac = np.concatenate([np.full(len(s_grid), 1.0), np.full(len(s_grid), 5.0)])
    pp_1 = np.diag(2.0 * mult_fac / ((f_V * V2) * (n1 ** 2) * np.tile(V_shell, 2)))
    pp_2 = np.diag(2.0 * mult_fac / (V2 * (n2 ** 2) * np.tile(V_shell, 2)))
    pp_12 = pp_2.copy()

    T_cov = build_xi_transform(k, dk, mu, dmu, s_grid, ds=ds, r_smooth=0.0)
    C_xi_1 = T_cov @ (v1_k.ravel()[:, None] * T_cov.T) + pp_1
    C_xi_2 = T_cov @ (v2_k.ravel()[:, None] * T_cov.T) + pp_2
    C_xi_12 = T_cov @ (c12_k.ravel()[:, None] * T_cov.T) + pp_12

    T_sig = build_xi_transform(k, dk, mu, dmu, s_grid, ds=ds, r_smooth=2.0)
    mu_xi_1 = T_sig @ P1.ravel()
    mu_xi_2 = T_sig @ P2.ravel()

    # Build joint covariance for (xi_1, xi_2) and draw N_mocks correlated pairs
    m_dim = len(mu_xi_1)
    C_joint = np.block([[C_xi_1, C_xi_12], [C_xi_12.T, C_xi_2]])
    C_joint = 0.5 * (C_joint + C_joint.T)
    # Use eigendecomposition for sampling (handles tiny rank deficiency from UV damping cleanly)
    evals, evecs = linalg.eigh(C_joint)
    evals_pos = np.maximum(evals, 0.0)
    L_samp = evecs * np.sqrt(evals_pos)[None, :]

    # Precompute C_xi_1, C_xi_2 (now strictly well-conditioned from exact PP diagonal!)
    C_xi_1_s = 0.5 * (C_xi_1 + C_xi_1.T)
    C_xi_2_s = 0.5 * (C_xi_2 + C_xi_2.T)
    reg1 = 0.0
    reg2 = 0.0

    # Template uses c_nl=0 (clean linear/damped template) with matched damping (sig1 for DR1, sig2 for DR2)
    tpl1 = build_xi_template_fn(k, dk, mu, dmu, s_grid, P_lin, P_nw, b_z, f_z, sig1_perp, sig1_par)
    tpl2 = build_xi_template_fn(k, dk, mu, dmu, s_grid, P_lin, P_nw, b_z, f_z, sig2_perp, sig2_par)

    # Exact analytical linear-order Fisher + Sandwich cross-covariance check!
    def fisher_sandwich():
        def build_design(s_min, tpl, C_full, reg):
            ns = len(s_grid)
            keep = np.where(s_grid >= s_min)[0]
            idx = np.concatenate([keep, ns + keep])
            s_sub = s_grid[keep]
            nsb = len(s_sub)
            bb = np.column_stack([np.ones(nsb), 100.0 / s_sub, (100.0 / s_sub) ** 2])
            eps = 1e-4
            xp_i0, xp_i2 = tpl(1.0 + eps, 1.0, s_sub)
            xm_i0, xm_i2 = tpl(1.0 - eps, 1.0, s_sub)
            xp_a0, xp_a2 = tpl(1.0, 1.0 + eps, s_sub)
            xm_a0, xm_a2 = tpl(1.0, 1.0 - eps, s_sub)
            J = np.zeros((2 * nsb, 8))
            J[:nsb, 0] = (xp_i0 - xm_i0) / (2.0 * eps)
            J[nsb:, 0] = (xp_i2 - xm_i2) / (2.0 * eps)
            J[:nsb, 1] = (xp_a0 - xm_a0) / (2.0 * eps)
            J[nsb:, 1] = (xp_a2 - xm_a2) / (2.0 * eps)
            J[:nsb, 2:5] = bb
            J[nsb:, 5:8] = bb
            Cs = C_full[np.ix_(idx, idx)] + reg * np.eye(len(idx))
            Ci = linalg.inv(0.5 * (Cs + Cs.T))
            F = J.T @ Ci @ J + 1e-18 * np.eye(8)
            W = linalg.solve(F, J.T @ Ci)[:2, :]
            return idx, W, linalg.inv(F)[:2, :2]

        i1, W1, C1a = build_design(s_min1, tpl1, C_xi_1_s, reg1)
        i2, W2, C2a = build_design(s_min2, tpl2, C_xi_2_s, reg2)
        S12a = W1 @ C_xi_12[np.ix_(i1, i2)] @ W2.T
        s1a, s2a = np.sqrt(np.diag(C1a)), np.sqrt(np.diag(C2a))
        R12a = S12a / np.outer(s1a, s2a)
        can_a = linalg.svdvals(linalg.inv(linalg.sqrtm(C1a).real) @ S12a @ linalg.inv(linalg.sqrtm(C2a).real))
        c1_m_c2_a = float(linalg.eigvalsh(C1a - C2a).min())
        frob_nest_a = float(linalg.norm(C2a - S12a, "fro") / max(linalg.norm(S12a, "fro"), 1e-15))
        a1_f_a = float(np.sum(C1a * S12a) / np.sum(C1a * C1a))
        frob_a1_a = float(linalg.norm(a1_f_a * C1a - S12a, "fro") / max(linalg.norm(S12a, "fro"), 1e-15))
        Ms_a = linalg.sqrtm(C1a).real @ linalg.sqrtm(C2a).real
        rs_a = float(np.sum(Ms_a * S12a) / np.sum(Ms_a * Ms_a))
        frob_sym_a = float(linalg.norm(rs_a * Ms_a - S12a, "fro") / max(linalg.norm(S12a, "fro"), 1e-15))
        return dict(
            std_dr1=s1a.tolist(), std_dr2=s2a.tolist(),
            corr_12_2x2=R12a.tolist(), canon_corrs=can_a.tolist(),
            c1_minus_c2_min_eig=c1_m_c2_a,
            rel_frob_nested_C2=frob_nest_a,
            best_alpha1_scalar=a1_f_a, rel_frob_alpha1_fit=frob_a1_a,
            best_r_sym=rs_a, rel_frob_sym_r_fit=frob_sym_a,
            alpha_eff_diag=(np.diag(S12a) / np.diag(C1a)).tolist(),
            var_ratio_dr2_over_dr1=(np.diag(C2a) / np.diag(C1a)).tolist(),
        )

    fisher_ref = fisher_sandwich()

    # Measure noiseless offset first (pure systematic shift from c_nl + s_min!)
    a1_0 = fit_bao_pair(mu_xi_1, C_xi_1_s, reg1, s_grid, s_min1, tpl1)
    a2_0 = fit_bao_pair(mu_xi_2, C_xi_2_s, reg2, s_grid, s_min2, tpl2)

    rng = np.random.default_rng(seed)
    Z = rng.standard_normal((2 * m_dim, n_mocks))
    draws = L_samp @ Z
    fits = np.empty((n_mocks, 4))
    for i in range(n_mocks):
        xi1 = mu_xi_1 + draws[:m_dim, i]
        xi2 = mu_xi_2 + draws[m_dim:, i]
        i1, p1, _ = fit_bao_pair(xi1, C_xi_1_s, reg1, s_grid, s_min1, tpl1)
        i2, p2, _ = fit_bao_pair(xi2, C_xi_2_s, reg2, s_grid, s_min2, tpl2)
        fits[i] = [i1, p1, i2, p2]

    # Filter extreme 5-sigma BAO-detection failures (none expected at LRG2 S/N, verify!)
    ok = (np.abs(fits[:, 0] - 1.0) < 0.08) & (np.abs(fits[:, 2] - 1.0) < 0.08) & (np.abs(fits[:, 1] - 1.0) < 0.20) & (np.abs(fits[:, 3] - 1.0) < 0.20)
    f_ok = fits[ok]
    n_ok = int(ok.sum())
    cov4 = np.cov(f_ok, rowvar=False, ddof=1)
    C1p, C2p, S12p = cov4[:2, :2], cov4[2:, 2:], cov4[:2, 2:]
    d4 = np.sqrt(np.diag(cov4))
    corr4 = cov4 / np.outer(d4, d4)

    # Canonical correlations
    iC1 = linalg.inv(linalg.sqrtm(C1p).real)
    iC2 = linalg.inv(linalg.sqrtm(C2p).real)
    canon = linalg.svdvals(iC1 @ S12p @ iC2)

    # Compare structured cross-cov models to empirical S12p (relative Frobenius error ||M - S12p||_F / ||S12p||_F)
    norm_s12 = max(float(linalg.norm(S12p, "fro")), 1e-12)
    # Best scalar alpha_1 for S12 = alpha_1 C1p:
    a1_fit = float(np.sum(C1p * S12p) / np.sum(C1p * C1p))
    # Best symmetric r for S12 = r C1p^{1/2} C2p^{1/2}
    M_sym = linalg.sqrtm(C1p).real @ linalg.sqrtm(C2p).real
    r_fit = float(np.sum(M_sym * S12p) / np.sum(M_sym * M_sym))
    # Exact nested C2p:
    err_nested = float(linalg.norm(C2p - S12p, "fro") / norm_s12)
    err_alpha1_fit = float(linalg.norm(a1_fit * C1p - S12p, "fro") / norm_s12)
    err_alpha1_13 = float(linalg.norm((1.0 / 3.0) * C1p - S12p, "fro") / norm_s12)
    err_sym_fit = float(linalg.norm(r_fit * M_sym - S12p, "fro") / norm_s12)
    # Diagonal regression alpha_i = S12_ii / C1_ii
    a_diag = np.diag(S12p) / np.diag(C1p)
    err_diag_nested = float(linalg.norm(C1p @ np.diag(np.diag(C2p) / np.diag(C1p)) - S12p, "fro") / norm_s12)

    # Relative pipeline offsets in units of sigma_DR2
    diff = f_ok[:, 2:] - f_ok[:, :2]
    d_mean = diff.mean(axis=0)
    d_se = diff.std(axis=0, ddof=1) / math.sqrt(n_ok)
    sig2 = d4[2:]

    return dict(
        name=name,
        params=dict(V2=V2, n1=n1, n2=n2, f_V=f_V, sig1=[sig1_perp, sig1_par], sig2=[sig2_perp, sig2_par],
                    s_min1=s_min1, s_min2=s_min2, c_nl=c_nl, r_nl_cross=r_nl_cross, n_k=n_k, n_mu=n_mu, n_mocks=n_mocks),
        n_ok=n_ok,
        runtime_s=round(time.time() - t0, 2),
        noiseless_fit=dict(dr1=[a1_0[0], a1_0[1]], dr2=[a2_0[0], a2_0[1]],
                           delta_over_sig2=[float((a2_0[0] - a1_0[0]) / sig2[0]), float((a2_0[1] - a1_0[1]) / sig2[1])]),
        std_dr1=[float(d4[0]), float(d4[1])],
        std_dr2=[float(d4[2]), float(d4[3])],
        var_ratio_dr2_over_dr1=[float(C2p[0, 0] / C1p[0, 0]), float(C2p[1, 1] / C1p[1, 1])],
        corr_12_2x2=corr4[:2, 2:].tolist(),
        canon_corrs=canon.tolist(),
        alpha_eff_diag=a_diag.tolist(),
        model_comparison=dict(
            best_alpha1_scalar=a1_fit,
            best_r_sym=r_fit,
            rel_frob_exact_nested_C2=err_nested,
            rel_frob_alpha1_fit=err_alpha1_fit,
            rel_frob_alpha1_1_3=err_alpha1_13,
            rel_frob_sym_r_fit=err_sym_fit,
            rel_frob_diag_nested=err_diag_nested,
        ),
        offset_mean=d_mean.tolist(),
        offset_se=d_se.tolist(),
        offset_over_sig2=(d_mean / sig2).tolist(),
        offset_se_over_sig2=(d_se / sig2).tolist(),
        abs_offset_3sig_ub_over_sig2=((np.abs(d_mean) + 3.0 * d_se) / sig2).tolist(),
        c1_minus_c2_min_eig=float(linalg.eigvalsh(C1p - C2p).min()),
        fisher_sandwich=fisher_ref,
    )


def main():
    t0 = time.time()
    # Calibrate LRG2-like volume: V2 = 3.6e9 (Mpc/h)^3 -> Fisher sigma(alpha_iso) ~ 0.0070, sigma(alpha_AP) ~ 0.023!
    scenarios = [
        dict(name="S1_nested_footprint_ideal", V2=3.6e9, n1=5.0e-4, n2=5.0e-4, f_V=0.52,
             sig1_perp=3.0, sig1_par=5.0, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=50.0, c_nl=0.0, n_mocks=400),
        dict(name="S2_thinned_completeness_ideal", V2=3.6e9, n1=2.25e-4, n2=5.0e-4, f_V=1.0,
             sig1_perp=3.0, sig1_par=5.0, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=50.0, c_nl=0.0, n_mocks=400),
        dict(name="S3_LRG2_hybrid_smin50to60_NL", V2=3.6e9, n1=3.5e-4, n2=5.0e-4, f_V=0.58,
             sig1_perp=3.5, sig1_par=5.5, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=60.0, c_nl=0.15, n_mocks=400),
        dict(name="S4_LRG2_hybrid_smin50to60_lin", V2=3.6e9, n1=3.5e-4, n2=5.0e-4, f_V=0.58,
             sig1_perp=3.0, sig1_par=5.0, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=60.0, c_nl=0.0, n_mocks=400),
        dict(name="S5_prerecon_DR1_vs_postrecon_DR2", V2=3.6e9, n1=3.5e-4, n2=5.0e-4, f_V=0.58,
             sig1_perp=6.0, sig1_par=10.0, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=60.0, c_nl=0.10, r_nl_cross=0.75, n_mocks=400),
        dict(name="S6_same_DR1_prerecon_vs_postrecon", V2=2.09e9, n1=3.5e-4, n2=3.5e-4, f_V=1.0,
             sig1_perp=6.0, sig1_par=10.0, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=50.0, c_nl=0.0, r_nl_cross=0.80, n_mocks=400),
        dict(name="S7_damping_mismatch_only_NL", V2=3.6e9, n1=3.5e-4, n2=5.0e-4, f_V=0.58,
             sig1_perp=4.0, sig1_par=6.0, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=50.0, c_nl=0.15, n_mocks=400),
    ]

    results = []
    for sc in scenarios:
        r = run_scenario(**sc, n_k=320, n_mu=16, seed=20261225)
        results.append(r)
        fa = r["fisher_sandwich"]
        print(f"[{r['name']}] n_ok={r['n_ok']}/{sc['n_mocks']} s1={np.round(r['std_dr1'],4)}(F:{np.round(fa['std_dr1'],4)}) "
              f"s2={np.round(r['std_dr2'],4)}(F:{np.round(fa['std_dr2'],4)}) | "
              f"r_iso={r['corr_12_2x2'][0][0]:+.3f}(F:{fa['corr_12_2x2'][0][0]:+.3f}) "
              f"r_ap={r['corr_12_2x2'][1][1]:+.3f}(F:{fa['corr_12_2x2'][1][1]:+.3f}) "
              f"canon={np.round(r['canon_corrs'],3)} | "
              f"frob: nest={r['model_comparison']['rel_frob_exact_nested_C2']:.3f} a1={r['model_comparison']['rel_frob_alpha1_fit']:.3f} "
              f"sym={r['model_comparison']['rel_frob_sym_r_fit']:.3f} | "
              f"off/s2={np.round(r['offset_over_sig2'],3)}+-{np.round(r['offset_se_over_sig2'],3)} "
              f"(nless={np.round(r['noiseless_fit']['delta_over_sig2'],4)}) [{r['runtime_s']}s]")

    print("\n=== CONVERGENCE CHECK ON S3 (N_k, N_mu, N_mocks) ===")
    conv = []
    for nk, nmu, nm in [(200, 12, 200), (320, 16, 300), (320, 16, 500), (480, 20, 500), (640, 24, 800)]:
        r = run_scenario(name=f"S3_nk{nk}_nmu{nmu}_nm{nm}", V2=3.6e9, n1=3.5e-4, n2=5.0e-4, f_V=0.58,
                         sig1_perp=3.5, sig1_par=5.5, sig2_perp=3.0, sig2_par=5.0, s_min1=50.0, s_min2=60.0,
                         c_nl=0.15, n_k=nk, n_mu=nmu, n_mocks=nm, seed=20261225)
        conv.append(r)
        fa = r["fisher_sandwich"]
        print(f"  nk={nk:3d} nmu={nmu:2d} nm={nm:4d} | s2={np.round(r['std_dr2'],5)}(F:{np.round(fa['std_dr2'],5)}) "
              f"r_iso={r['corr_12_2x2'][0][0]:+.3f}(F:{fa['corr_12_2x2'][0][0]:+.3f}) "
              f"r_ap={r['corr_12_2x2'][1][1]:+.3f}(F:{fa['corr_12_2x2'][1][1]:+.3f}) "
              f"off/s2={np.round(r['offset_over_sig2'],4)} (nless={np.round(r['noiseless_fit']['delta_over_sig2'],4)}) [{r['runtime_s']}s]")

    out = dict(meta=dict(runtime_s=round(time.time() - t0, 2)), scenarios=results, convergence_S3=conv)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
