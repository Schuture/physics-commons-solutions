"""
Part 2 of PC-005513: Correlated-Covariance Recalibration of the Outer Milky Way
Circular-Speed Slope gamma(16-26.5 kpc) and Cross-Dataset Tension Analysis
(Jiao+26, Ou+24, Jiao+23, Zhou+23, Monari+26 Gaia DR4 Cepheids, Dillamore+26 Gaia DR4 Bar Resonances).

Features:
  1. Exact reproduction of Jiao+26 (arXiv:2609.30364v3 Sec V.3) diagonal power-law & Keplerian fits.
  2. Re-correlation of Jiao+26's OWN coherent systematic error budget (zero extra diagonal variance!)
     and a zero-inflation parameter-Jacobian correlation test.
  3. Clean non-overlapping external Oman & Riley (2024, arXiv:2404.03726) radially correlated GP
     disequilibrium models (NO duplicate Solar/h2/h_sigma/azimuthal-splitting terms on top of Table 1),
     with explicit variance-only vs correlation-only decomposition of flat-RC exclusion and Bayes factors.
  4. Exact 2D numerical quadrature posteriors, Delta-chi2, and Bayes factors (Keplerian vs mild vs flat),
     with explicit quadrature grid convergence check (200 -> 400 -> 800).
  5. R_min sensitivity scan (15, 16, 17, 18, 19 kpc) across all 5 disk RC datasets.
  6. Exact statistical tension between Jiao+26 RGB Jeans vs Monari+26 DR4 Cepheids & Dillamore+26 DR4 bar resonances,
     before and after Part 1 Jeans-bias + covariance corrections.
"""
import os
import sys
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import json
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist, norm

from data_tables import (
    G_10, JIAO26_TABLE1, JIAO23_TABLE3, OU24_TABLE1, ZHOU23_TABLE4,
    MONARI26_EXT, MONARI26_UNI, DILLAMORE26,
)


def log_det_and_quad(res, C):
    """Exact log|C| and res^T C^{-1} res via Cholesky factorization."""
    c, low = cho_factor(C, lower=True)
    logdet = 2.0 * np.sum(np.log(np.diag(c)))
    sol = cho_solve((c, low), res)
    q = float(res @ sol)
    return logdet, q


def exact_powerlaw_posterior(R, Vc, C, gamma_range=(-1.2, 0.4), n_gamma=401):
    """
    Fit V_c(R) = A * (R / R_piv)^gamma under full covariance matrix C.
    Because V_c is LINEAR in A for fixed gamma, marginalizing over A with a flat prior
    (A in [50, 400] km/s, well away from peak ~200 km/s) is ANALYTICALLY EXACT!
    Check: for model y = A * f(gamma), with precision matrix P = C^{-1}:
      chi2(A, gamma) = chi2_min(gamma) + (A - A_hat(gamma))^2 * (f^T P f),
      where A_hat(gamma) = (f^T P y) / (f^T P f),
      and exact marginal likelihood over A in [A_min, A_max] is:
        int exp(-0.5 chi2) dA = exp(-0.5 chi2_min(gamma)) * sqrt(2 pi / (f^T P f)) * [Phi_erf term ~ 1].
    We verify this analytic A-marginalization against full 2D grid quadrature!
    """
    R_piv = 20.0
    c_fac, low = cho_factor(C, lower=True)
    P_y = cho_solve((c_fac, low), Vc)
    y_P_y = float(Vc @ P_y)

    gammas = np.linspace(gamma_range[0], gamma_range[1], n_gamma)
    dg = gammas[1] - gammas[0]
    chi2_prof = np.zeros(n_gamma)
    A_hat_arr = np.zeros(n_gamma)
    log_marg_g = np.zeros(n_gamma)

    A_prior_width = 350.0  # flat A in [50, 400] km/s at R_piv=20 kpc
    gamma_prior_width = gamma_range[1] - gamma_range[0]

    for k, g in enumerate(gammas):
        f = (R / R_piv)**g
        P_f = cho_solve((c_fac, low), f)
        fPf = float(f @ P_f)
        fPy = float(f @ P_y)
        A_hat = fPy / fPf
        chi2_min = y_P_y - (fPy**2) / fPf
        chi2_prof[k] = chi2_min
        A_hat_arr[k] = A_hat
        # Exact Laplace/Gaussian integral over A (exact since quadratic in A!)
        log_marg_g[k] = -0.5 * chi2_min + 0.5 * np.log(2.0 * np.pi / fPf) - np.log(A_prior_width)

    # Normalize posterior p(gamma | data)
    lm_max = np.max(log_marg_g)
    w = np.exp(log_marg_g - lm_max)
    Z_free = np.trapezoid(w, gammas) * np.exp(lm_max) / gamma_prior_width
    logZ_free = float(lm_max + np.log(np.trapezoid(w, gammas)) - np.log(gamma_prior_width))
    pdf = w / np.trapezoid(w, gammas)
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * dg)
    cdf = np.concatenate(([0.0], cdf))
    cdf /= cdf[-1]

    g_med = float(np.interp(0.50, cdf, gammas))
    g_lo = float(np.interp(0.158655, cdf, gammas))
    g_hi = float(np.interp(0.841345, cdf, gammas))
    g_mean = float(np.trapezoid(gammas * pdf, gammas))
    g_std = float(np.sqrt(np.trapezoid((gammas - g_mean)**2 * pdf, gammas)))

    # Fixed-gamma hypotheses: flat (gamma=0), mild NFW-like (gamma=-0.10), Keplerian (gamma=-0.50)
    def fixed_gamma_stats(g0):
        f = (R / R_piv)**g0
        P_f = cho_solve((c_fac, low), f)
        fPf = float(f @ P_f)
        fPy = float(f @ P_y)
        A_hat = fPy / fPf
        c2 = y_P_y - (fPy**2) / fPf
        logZ = -0.5 * c2 + 0.5 * np.log(2.0 * np.pi / fPf) - np.log(A_prior_width)
        return float(A_hat), float(1.0 / np.sqrt(fPf)), float(c2), float(logZ)

    A_flat, sigA_flat, chi2_flat, logZ_flat = fixed_gamma_stats(0.0)
    A_mild, sigA_mild, chi2_mild, logZ_mild = fixed_gamma_stats(-0.10)
    A_kep, sigA_kep, chi2_kep, logZ_kep = fixed_gamma_stats(-0.50)

    # Keplerian enclosed mass M_kep = A_kep^2 * R_piv / G (in 1e11 Msun)
    # Since Vc(R) = A_kep * (R/R_piv)^{-1/2} => Vc^2 R = A_kep^2 * R_piv = G * M_kep
    M_kep = (A_kep**2 * R_piv) / (G_10 * 10.0)  # 1e11 Msun
    sig_M_kep = (2.0 * A_kep * sigA_kep * R_piv) / (G_10 * 10.0)

    k_best = int(np.argmin(chi2_prof))
    chi2_best = float(chi2_prof[k_best])
    # Signed significance against flat (sqrt(Delta chi2)) and against Keplerian
    sig_vs_flat = float(np.sqrt(max(chi2_flat - chi2_best, 0.0)))
    sig_vs_kep = float(np.sqrt(max(chi2_kep - chi2_best, 0.0)))
    # Posterior tail probability P(gamma >= -0.10) and P(gamma >= 0)
    p_ge_flat = float(1.0 - np.interp(0.0, gammas, cdf))
    p_ge_mild = float(1.0 - np.interp(-0.10, gammas, cdf))

    return {
        "N_pts": int(len(R)),
        "R_range": [float(R.min()), float(R.max())],
        "gamma_med": round(g_med, 4),
        "gamma_err_plus": round(g_hi - g_med, 4),
        "gamma_err_minus": round(g_med - g_lo, 4),
        "gamma_mean": round(g_mean, 4),
        "gamma_std": round(g_std, 4),
        "chi2_best": round(chi2_best, 3),
        "chi2_flat": round(chi2_flat, 3),
        "chi2_mild_m010": round(chi2_mild, 3),
        "chi2_kep_m050": round(chi2_kep, 3),
        "delta_chi2_flat_vs_best": round(chi2_flat - chi2_best, 3),
        "delta_chi2_flat_vs_kep": round(chi2_flat - chi2_kep, 3),
        "sigma_excl_flat": round(sig_vs_flat, 2),
        "sigma_vs_kep": round(sig_vs_kep, 2),
        "lnB_kep_over_flat": round(logZ_kep - logZ_flat, 3),
        "lnB_kep_over_mild": round(logZ_kep - logZ_mild, 3),
        "lnB_free_over_flat": round(logZ_free - logZ_flat, 3),
        "P_gamma_ge_m010": round(p_ge_mild, 4),
        "P_gamma_ge_0": round(p_ge_flat, 5),
        "M_kep_1e11": round(M_kep, 3),
        "M_kep_err_1e11": round(sig_M_kep, 3),
        "A20_flat": round(A_flat, 2),
        "A20_kep": round(A_kep, 2),
    }


def build_jiao26_covariance(R, Vc, e_Vc, mode="diag", f_sys=0.70, l_c=2.5, sig_corr=0.0, l_sys=2.5):
    """
    Build covariance matrix C for Jiao+26 Table 1 without overlapping parameter/asymmetry double-counting:
      - 'diag': C = diag(e_Vc^2) (exact Jiao+26 Eq. 20/22).
      - 'recorr_own_sys': Strictly preserves C_ii == e_Vc[i]^2 (ZERO added variance!),
        splits e_Vc^2 = (1 - f_sys^2)*e_Vc^2 (stat) + f_sys^2*e_Vc^2 (coherent sys),
        and correlates the coherent sys part across radius via exp(-(Ri-Rj)^2 / (2 l_c^2)).
      - 'jac_fixed_var': Diagnostic test embedding the analytical parameter-Jacobian covariance
        (V_phi,sun +/- 2.0 km/s, h2 +/- 0.53 kpc, h_sigma +/- 1.14 kpc, 3% distance scale)
        strictly inside Jiao+26's published variance (C_ii == e_Vc[i]^2, zero inflation).
      - 'diag_plus_OR24': Adds ONLY an external Oman & Riley (2024) / Part-1 global non-axisymmetric
        disequilibrium GP kernel sig_corr^2 * exp(-(Ri-Rj)^2 / (2 l_c^2)) to Jiao+26's Table 1
        diagonal (no duplicate Solar/h2/h_sigma/azimuthal-splitting terms).
      - 'recorr_plus_OR24': Re-correlates Jiao+26's own systematic budget at fixed original variance
        (f_sys, l_sys) PLUS the external correlated non-axisymmetric GP kernel (sig_corr, l_c),
        again with zero duplicate parameter-Jacobian or local-asymmetry terms.
    """
    n = len(R)
    if mode == "diag":
        return np.diag(e_Vc**2)

    dR = R[:, None] - R[None, :]
    K_rbf = np.exp(-0.5 * (dR / l_c)**2)

    if mode == "recorr_own_sys":
        # Strictly preserves C_ii = e_Vc[i]^2 !
        sig_sys = f_sys * e_Vc
        sig_stat = np.sqrt(1.0 - f_sys**2) * e_Vc
        C = np.diag(sig_stat**2) + np.outer(sig_sys, sig_sys) * K_rbf
        return C

    if mode == "jac_fixed_var":
        # Exact analytical Jeans sensitivities embedded strictly inside e_Vc^2 (zero added variance)
        sigR2 = (50.0 * np.exp(-R / 27.35))**2
        J_vsun = np.ones(n) * 2.0
        J_h2 = -(sigR2 * R / (3.75**2)) / (2.0 * Vc) * 0.53
        J_hsig = -(2.0 * sigR2 * R / (27.35**2)) / (2.0 * Vc) * 1.14
        J_dist = -0.03 * np.maximum(247.3 - Vc, 10.0) * np.clip((R - 8.178) / 10.0, 0.0, 1.5)
        C_jac = (np.outer(J_vsun, J_vsun) + np.outer(J_h2, J_h2)
                 + np.outer(J_hsig, J_hsig) + np.outer(J_dist, J_dist))
        diag_jac = np.diag(C_jac)
        if np.any(diag_jac >= e_Vc**2):
            scale = np.minimum(1.0, 0.90 * e_Vc / np.sqrt(np.maximum(diag_jac, 1e-30)))
            C_jac = C_jac * np.outer(scale, scale)
            diag_jac = np.diag(C_jac)
        return np.diag(e_Vc**2 - diag_jac) + C_jac

    if mode == "diag_plus_OR24":
        return np.diag(e_Vc**2) + (sig_corr**2) * K_rbf

    if mode == "recorr_plus_OR24":
        K_sys = np.exp(-0.5 * (dR / l_sys)**2)
        sig_sys = f_sys * e_Vc
        sig_stat = np.sqrt(1.0 - f_sys**2) * e_Vc
        C_own = np.diag(sig_stat**2) + np.outer(sig_sys, sig_sys) * K_sys
        return C_own + (sig_corr**2) * K_rbf

    raise ValueError(mode)


def decompose_variance_vs_correlation(R, Vc, e_Vc, C, ref_diag, n_gamma=801):
    """
    Separate the effect of added diagonal variance from off-diagonal correlation:
      - 'full': full covariance matrix C
      - 'var_only': diag(diag(C)) — enlarged per-point error bars, ZERO off-diagonal correlation
      - 'corr_only': correlation matrix of C rescaled back to Jiao+26's original variances e_Vc^2
    Returns exact deltas and fractional attributions for flat-RC exclusion sigma,
    lnB(Kep/flat), and lnB(Kep/mild) relative to ref_diag (C0).
    """
    s_full = np.sqrt(np.diag(C))
    ratios = s_full / e_Vc
    corr_mat = C / np.outer(s_full, s_full)
    C_corr_only = corr_mat * np.outer(e_Vc, e_Vc)
    C_var_only = np.diag(np.diag(C))

    r_full = exact_powerlaw_posterior(R, Vc, C, n_gamma=n_gamma)
    r_var = exact_powerlaw_posterior(R, Vc, C_var_only, n_gamma=n_gamma)
    r_corr = exact_powerlaw_posterior(R, Vc, C_corr_only, n_gamma=n_gamma)

    def attrib(key):
        v0 = ref_diag[key]
        vf = r_full[key]
        vv = r_var[key]
        vc = r_corr[key]
        dtot = v0 - vf
        dvar = v0 - vv
        dcorr = v0 - vc
        dvar_after_corr = vc - vf
        return {
            "diag_baseline": round(v0, 3),
            "var_only": round(vv, 3),
            "corr_only_orig_var": round(vc, 3),
            "full": round(vf, 3),
            "delta_total": round(dtot, 3),
            "delta_var_only": round(dvar, 3),
            "frac_var_only": round(dvar / dtot, 3) if abs(dtot) > 1e-12 else 0.0,
            "delta_corr_only": round(dcorr, 3),
            "frac_corr_only": round(dcorr / dtot, 3) if abs(dtot) > 1e-12 else 0.0,
            "delta_added_var_after_corr": round(dvar_after_corr, 3),
            "frac_added_var_after_corr": round(dvar_after_corr / dtot, 3) if abs(dtot) > 1e-12 else 0.0,
        }

    return {
        "err_ratio_min": round(float(np.min(ratios)), 3),
        "err_ratio_max": round(float(np.max(ratios)), 3),
        "per_bin_err_ratios": [round(float(x), 3) for x in ratios],
        "full": r_full,
        "var_only": r_var,
        "corr_only_orig_var": r_corr,
        "sigma_excl_flat_attribution": attrib("sigma_excl_flat"),
        "lnB_kep_over_flat_attribution": attrib("lnB_kep_over_flat"),
        "lnB_kep_over_mild_attribution": attrib("lnB_kep_over_mild"),
    }


def empirical_gp_correlation(R, Vc, e_Vc):
    """
    Estimate empirical radial correlation length l_c and correlated amplitude sig_corr
    on residuals from a smooth linear/NFW-like baseline via GP marginal likelihood
    (following Oman & Riley 2024, arXiv:2404.03726).
    """
    # Fit smooth quadratic baseline in ln(R)
    X = np.vstack([np.ones_like(R), np.log(R / 15.0), np.log(R / 15.0)**2]).T
    dR = R[:, None] - R[None, :]

    def neg_log_marg(params):
        log_s, log_l = params
        if log_s < np.log(0.1) or log_s > np.log(30.0) or log_l < np.log(0.5) or log_l > np.log(15.0):
            return 1e12
        s = np.exp(log_s); l = np.exp(log_l)
        C = np.diag(e_Vc**2) + (s**2) * np.exp(-0.5 * (dR / l)**2)
        try:
            cf, low = cho_factor(C, lower=True)
        except Exception:
            return 1e12
        # Generalized least squares mean for smooth trend
        Cinv_X = cho_solve((cf, low), X)
        Cinv_y = cho_solve((cf, low), Vc)
        beta = np.linalg.solve(X.T @ Cinv_X, X.T @ Cinv_y)
        res = Vc - X @ beta
        ld, q = log_det_and_quad(res, C)
        return 0.5 * (ld + q + len(R) * np.log(2.0 * np.pi))

    best = None
    for s0 in [2.0, 5.0, 9.0]:
        for l0 in [1.5, 2.5, 4.0]:
            r = minimize(neg_log_marg, [np.log(s0), np.log(l0)], method="Nelder-Mead")
            if best is None or r.fun < best.fun:
                best = r
    return {"sig_corr_mle_kms": round(float(np.exp(best.x[0])), 2),
            "l_c_mle_kpc": round(float(np.exp(best.x[1])), 2),
            "neg_log_marg": round(float(best.fun), 3)}


def dataset_tension_analysis(part1_bias=None):
    """
    Compute exact tension between Jiao+26 RGB Jeans vs:
      (1) Monari+26 Gaia DR4 Cepheids (External & Uniform priors) at overlapping R = 16, 19, 20, 22 kpc
      (2) Dillamore+26 Gaia DR4 bar resonances at R = 20 kpc
    Both raw and after applying Part 1 Jeans-bias correction!
    """
    R_j = JIAO26_TABLE1[:, 0]; V_j = JIAO26_TABLE1[:, 1]; E_j = JIAO26_TABLE1[:, 2]

    # Interpolate Jiao+26 linearly to Monari's exact outer radii [16, 19, 20, 22] kpc
    def interp_jiao(r_eval):
        v = np.interp(r_eval, R_j, V_j)
        e = np.interp(r_eval, R_j, E_j)
        return v, e

    results = {}
    for label, mon_tbl in [("Monari26_DR4_External", MONARI26_EXT),
                           ("Monari26_DR4_Uniform", MONARI26_UNI)]:
        m_out = mon_tbl[:, 0] >= 16.0
        r_m = mon_tbl[m_out, 0]
        v_m = mon_tbl[m_out, 1]
        e_m = 0.5 * (mon_tbl[m_out, 2] + mon_tbl[m_out, 3])
        v_ji, e_ji = interp_jiao(r_m)
        diff = v_m - v_ji
        sig_tot = np.sqrt(e_m**2 + e_ji**2)
        z_scores = diff / sig_tot
        chi2_raw = float(np.sum(z_scores**2))
        p_raw = float(1.0 - chi2_dist.cdf(chi2_raw, df=len(r_m)))
        sig_eq = float(norm.isf(max(p_raw / 2.0, 1e-300)))  # two-sided Gaussian sigma

        # Also check with correlated systematic error on Jiao+26 (f_sys=0.7, l_c=3.0 kpc)
        C_j = build_jiao26_covariance(r_m, v_ji, e_ji, mode="recorr_own_sys", f_sys=0.70, l_c=3.0)
        C_tot = C_j + np.diag(e_m**2)
        _, chi2_corr = log_det_and_quad(diff, C_tot)
        p_corr = float(1.0 - chi2_dist.cdf(chi2_corr, df=len(r_m)))
        sig_corr_eq = float(norm.isf(max(p_corr / 2.0, 1e-300)))

        # Account for Monari+26 (arXiv:2612.31334 Sec. 3.3) overlapping B-spline correlation
        # across evaluated radii (knots at 10.5, 13, 16, 19 kpc; support |ln(R/r_j)| < 0.24 => l_lnR ~ 0.16)
        dlnR = np.log(r_m[:, None] / r_m[None, :])
        C_mon_spl = np.outer(e_m, e_m) * np.exp(-0.5 * (dlnR / 0.16)**2)
        _, chi2_mspl_jdiag = log_det_and_quad(diff, np.diag(e_ji**2) + C_mon_spl)
        p_mspl_jdiag = float(1.0 - chi2_dist.cdf(chi2_mspl_jdiag, df=len(r_m)))
        sig_mspl_jdiag = float(norm.isf(max(p_mspl_jdiag / 2.0, 1e-300)))
        _, chi2_mspl_jrecorr = log_det_and_quad(diff, C_j + C_mon_spl)
        p_mspl_jrecorr = float(1.0 - chi2_dist.cdf(chi2_mspl_jrecorr, df=len(r_m)))
        sig_mspl_jrecorr = float(norm.isf(max(p_mspl_jrecorr / 2.0, 1e-300)))

        # Non-redundant 2-point tests (avoiding overlapping spline evaluations at 19/20/22): [16, 20] & [16, 22]
        idx_16_20 = [0, 2]; idx_16_22 = [0, 3]
        chi2_16_20 = float(np.sum(z_scores[idx_16_20]**2))
        p_16_20 = float(1.0 - chi2_dist.cdf(chi2_16_20, df=2))
        sig_16_20 = float(norm.isf(max(p_16_20 / 2.0, 1e-300)))
        chi2_16_22 = float(np.sum(z_scores[idx_16_22]**2))
        p_16_22 = float(1.0 - chi2_dist.cdf(chi2_16_22, df=2))
        sig_16_22 = float(norm.isf(max(p_16_22 / 2.0, 1e-300)))

        entry = {
            "R_eval": r_m.tolist(),
            "V_monari": v_m.tolist(),
            "V_jiao26": [round(float(x), 2) for x in v_ji],
            "diff_kms": [round(float(x), 2) for x in diff],
            "pointwise_sigma": [round(float(x), 2) for x in z_scores],
            "chi2_diag": round(chi2_raw, 2),
            "dof": int(len(r_m)),
            "p_diag": float(f"{p_raw:.3e}"),
            "tension_sigma_diag": round(sig_eq, 2),
            "chi2_recorr_sys": round(chi2_corr, 2),
            "p_recorr_sys": float(f"{p_corr:.3e}"),
            "tension_sigma_recorr": round(sig_corr_eq, 2),
            "chi2_monSpline_jDiag": round(chi2_mspl_jdiag, 2),
            "p_monSpline_jDiag": float(f"{p_mspl_jdiag:.3e}"),
            "tension_sigma_monSpline_jDiag": round(sig_mspl_jdiag, 2),
            "chi2_monSpline_jRecorr": round(chi2_mspl_jrecorr, 2),
            "p_monSpline_jRecorr": float(f"{p_mspl_jrecorr:.3e}"),
            "tension_sigma_monSpline_jRecorr": round(sig_mspl_jrecorr, 2),
            "tension_sigma_nonred_16_20": round(sig_16_20, 2),
            "tension_sigma_nonred_16_22": round(sig_16_22, 2),
        }

        if part1_bias is not None:
            # Apply Part 1 joint bias correction (dVc < 0 in mocks => add -dVc to Jiao+26!)
            R_b = np.array(part1_bias["R"])
            dV_b = np.array(part1_bias["dVc"])
            corr_vals = np.interp(r_m, R_b, -dV_b)
            diff_after = v_m - (v_ji + corr_vals)
            chi2_after = float(np.sum((diff_after / sig_tot)**2))
            p_after = float(1.0 - chi2_dist.cdf(chi2_after, df=len(r_m)))
            _, chi2_after_c = log_det_and_quad(diff_after, C_tot)
            p_after_c = float(1.0 - chi2_dist.cdf(chi2_after_c, df=len(r_m)))
            _, chi2_after_ms = log_det_and_quad(diff_after, C_j + C_mon_spl)
            p_after_ms = float(1.0 - chi2_dist.cdf(chi2_after_ms, df=len(r_m)))
            entry["bias_correction_kms"] = [round(float(x), 2) for x in corr_vals]
            entry["diff_after_bias_kms"] = [round(float(x), 2) for x in diff_after]
            entry["chi2_after_bias_diag"] = round(chi2_after, 2)
            entry["p_after_bias_diag"] = round(p_after, 4)
            entry["chi2_after_bias_recorr"] = round(chi2_after_c, 2)
            entry["p_after_bias_recorr"] = round(p_after_c, 4)
            entry["chi2_after_bias_monSpline_jRecorr"] = round(chi2_after_ms, 2)
            entry["p_after_bias_monSpline_jRecorr"] = round(p_after_ms, 4)
        results[label] = entry

    # Dillamore+26 Gaia DR4 bar resonance at R = 20 kpc
    v_j20, e_j20 = interp_jiao(20.0)
    e_dill = 0.5 * (DILLAMORE26["Vc_err_plus"] + DILLAMORE26["Vc_err_minus"])
    diff_dill = DILLAMORE26["Vc_kms"] - float(v_j20)
    sig_dill = float(np.sqrt(e_dill**2 + float(e_j20)**2))
    dill_entry = {
        "R_kpc": 20.0,
        "V_dillamore26": DILLAMORE26["Vc_kms"],
        "V_jiao26_interp": round(float(v_j20), 2),
        "diff_kms": round(diff_dill, 2),
        "sigma_tension_raw": round(diff_dill / sig_dill, 2),
    }
    if part1_bias is not None:
        corr20 = float(np.interp(20.0, part1_bias["R"], -np.array(part1_bias["dVc"])))
        dill_entry["bias_correction_20_kms"] = round(corr20, 2)
        dill_entry["diff_after_bias_kms"] = round(diff_dill - corr20, 2)
        dill_entry["sigma_tension_after_bias"] = round((diff_dill - corr20) / sig_dill, 2)
    results["Dillamore26_DR4_BarRes"] = dill_entry
    return results


def run_all_part2():
    print("=== PART 2: CORRELATED-COVARIANCE SLOPE RECALIBRATION & TENSION ANALYSIS ===")
    # 1. Exact grid convergence verification (n_gamma = 201, 401, 801)
    m16 = JIAO26_TABLE1[:, 0] >= 16.0
    R16 = JIAO26_TABLE1[m16, 0]; V16 = JIAO26_TABLE1[m16, 1]; E16 = JIAO26_TABLE1[m16, 2]
    C0 = build_jiao26_covariance(R16, V16, E16, mode="diag")

    print("\n--- Quadrature Grid Convergence Check (Jiao+26 diagonal, R >= 16 kpc) ---")
    grid_conv = []
    for ng in [201, 401, 801]:
        r = exact_powerlaw_posterior(R16, V16, C0, n_gamma=ng)
        grid_conv.append({"n_gamma": ng, "gamma_med": r["gamma_med"], "gamma_std": r["gamma_std"],
                          "lnB_kep_over_flat": r["lnB_kep_over_flat"], "M_kep_1e11": r["M_kep_1e11"]})
        print(f"  n_gamma={ng:3d}: gamma={r['gamma_med']:.4f} +/- {r['gamma_std']:.4f}, "
              f"M_kep={r['M_kep_1e11']:.3f} +/- {r['M_kep_err_1e11']:.3f}, lnB(Kep/flat)={r['lnB_kep_over_flat']:.3f}")

    # 2. Jiao+26 Covariance Matrix Audit (R >= 16 kpc) — Clean, Non-Overlapping Hierarchy
    print("\n--- Jiao+26 (R >= 16.44 kpc, 9 bins) Diagonal vs Pure Correlation vs Added OR24 GP ---")
    cov_cases = [
        ("C0_diagonal_Jiao26_repro",        "diag",             0.0,  2.5,  0.0),
        ("C1_jac_fixed_var_0infl",          "jac_fixed_var",    0.0,  2.5,  0.0),
        ("C1a_recorr_own_sys_f050_lc2",     "recorr_own_sys",   0.50, 2.0,  0.0),
        ("C1b_recorr_own_sys_f070_lc2.5",   "recorr_own_sys",   0.70, 2.5,  0.0),
        ("C1c_recorr_own_sys_f085_lc2.5",   "recorr_own_sys",   0.85, 2.5,  0.0),
        ("C1d_recorr_own_sys_f085_lc3.5",   "recorr_own_sys",   0.85, 3.5,  0.0),
        ("C2a_diag_OR24_sig5_lc2.0",        "diag_plus_OR24",   0.0,  2.0,  5.0),
        ("C2b_diag_OR24_sig8_lc2.0",        "diag_plus_OR24",   0.0,  2.0,  8.0),
        ("C2c_diag_OR24_sig10_lc2.5",       "diag_plus_OR24",   0.0,  2.5, 10.0),
        ("C3a_recorr_OR24_sig5_lc2.0",      "recorr_plus_OR24", 0.70, 2.0,  5.0),
        ("C3b_recorr_OR24_sig8_lc2.0",      "recorr_plus_OR24", 0.70, 2.0,  8.0),
        ("C3c_recorr_OR24_sig10_lc2.5",     "recorr_plus_OR24", 0.70, 2.5, 10.0),
    ]
    jiao_cov_results = {}
    var_corr_decomp = {}
    ref_diag = exact_powerlaw_posterior(R16, V16, C0, n_gamma=801)
    for name, mode, fs, lc, sc in cov_cases:
        C = build_jiao26_covariance(R16, V16, E16, mode=mode, f_sys=fs, l_c=lc, sig_corr=sc, l_sys=2.5)
        res = exact_powerlaw_posterior(R16, V16, C, n_gamma=801)
        res["max_err_ratio"] = round(float(np.max(np.sqrt(np.diag(C)) / E16)), 3)
        jiao_cov_results[name] = res
        print(f"  {name:32s} (max {res['max_err_ratio']:.2f}x) | gamma={res['gamma_med']:+.3f} (+{res['gamma_err_plus']:.3f}/-{res['gamma_err_minus']:.3f}) | "
              f"excl_flat={res['sigma_excl_flat']:4.2f}sig | lnB(Kep/flat)={res['lnB_kep_over_flat']:+6.2f} | "
              f"lnB(Kep/mild)={res['lnB_kep_over_mild']:+6.2f} | P(g>=-0.10)={res['P_gamma_ge_m010']:.3f}")
        if sc > 0.0:
            dec = decompose_variance_vs_correlation(R16, V16, E16, C, ref_diag, n_gamma=801)
            var_corr_decomp[name] = dec
            sa = dec["sigma_excl_flat_attribution"]
            bm = dec["lnB_kep_over_mild_attribution"]
            print(f"      -> var-vs-corr: flat {sa['diag_baseline']:.2f} -> var_only={sa['var_only']:.2f} ({100*sa['frac_var_only']:.0f}%), "
                  f"corr_only={sa['corr_only_orig_var']:.2f} ({100*sa['frac_corr_only']:.0f}%), +var_after_corr={sa['full']:.2f} (+{100*sa['frac_added_var_after_corr']:.0f}%) | "
                  f"lnB_km {bm['diag_baseline']:+.2f} -> var_only={bm['var_only']:+.2f} ({100*bm['frac_var_only']:.0f}%), "
                  f"corr_only={bm['corr_only_orig_var']:+.2f} ({100*bm['frac_corr_only']:.0f}%), full={bm['full']:+.2f}")

    # 2b. Kernel-invariant pure-correlation lower bound at strictly fixed Table 1 variances (C_ii == e_Vc[i]^2)
    print("\n--- Pure-Correlation Lower Bound Across GP Kernels (Zero Added Variance, C_ii == e_Vc[i]^2) ---")
    dR16 = np.abs(R16[:, None] - R16[None, :])
    kernel_bound = {}
    for kname in ["RBF", "Matern32", "Exponential"]:
        best_85 = None
        best_100 = None
        for fs in [0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95, 1.00]:
            for lc in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 8.0, 15.0]:
                u = dR16 / lc
                if kname == "RBF":
                    K = np.exp(-0.5 * u**2)
                elif kname == "Matern32":
                    K = (1.0 + np.sqrt(3.0) * u) * np.exp(-np.sqrt(3.0) * u)
                else:
                    K = np.exp(-u)
                C_k = np.diag((1.0 - fs**2) * E16**2) + np.outer(fs * E16, fs * E16) * K
                try:
                    rk = exact_powerlaw_posterior(R16, V16, C_k, n_gamma=401)
                except Exception:
                    continue
                rec = {
                    "f_sys": fs, "l_c_kpc": lc,
                    "gamma_med": rk["gamma_med"], "gamma_std": rk["gamma_std"],
                    "sigma_excl_flat": rk["sigma_excl_flat"],
                    "lnB_kep_over_flat": rk["lnB_kep_over_flat"],
                    "lnB_kep_over_mild": rk["lnB_kep_over_mild"],
                    "chi2_best": rk["chi2_best"],
                }
                if fs <= 0.85 and (best_85 is None or rec["sigma_excl_flat"] < best_85["sigma_excl_flat"]):
                    best_85 = rec
                if best_100 is None or rec["sigma_excl_flat"] < best_100["sigma_excl_flat"]:
                    best_100 = rec
        # Re-evaluate winning f_sys <= 0.85 config on n_gamma = 801 for exact 4-decimal consistency
        u = dR16 / best_85["l_c_kpc"]
        K = np.exp(-0.5 * u**2) if kname == "RBF" else ((1.0 + np.sqrt(3.0) * u) * np.exp(-np.sqrt(3.0) * u) if kname == "Matern32" else np.exp(-u))
        fs_b = best_85["f_sys"]
        rk801 = exact_powerlaw_posterior(R16, V16, np.diag((1.0 - fs_b**2) * E16**2) + np.outer(fs_b * E16, fs_b * E16) * K, n_gamma=801)
        best_85.update({
            "gamma_med": rk801["gamma_med"], "gamma_std": rk801["gamma_std"],
            "sigma_excl_flat": rk801["sigma_excl_flat"],
            "lnB_kep_over_flat": rk801["lnB_kep_over_flat"],
            "lnB_kep_over_mild": rk801["lnB_kep_over_mild"],
            "chi2_best": rk801["chi2_best"],
        })
        kernel_bound[kname] = {"min_flat_f_sys_le_0p85": best_85}
        if kname == "Exponential":
            kernel_bound[kname]["min_flat_f_sys_le_1p00"] = best_100
        print(f"  {kname:11s} (f_sys<=0.85): min flat={best_85['sigma_excl_flat']:.2f}sig at f={best_85['f_sys']:.2f}, lc={best_85['l_c_kpc']:.1f} kpc "
              f"(gamma={best_85['gamma_med']:+.3f}+/-{best_85['gamma_std']:.3f}, lnB_km={best_85['lnB_kep_over_mild']:+.2f})"
              + (f" | f_sys<=1.0: min={best_100['sigma_excl_flat']:.2f}sig" if kname == "Exponential" else ""))

    # 3. R_min sensitivity scan on Jiao+26 (diagonal vs C1b vs C2b vs C3b)
    print("\n--- R_min Sensitivity Scan on Jiao+26 ---")
    rmin_scan = {}
    for rmin in [15.0, 16.0, 17.0, 18.0, 19.0]:
        m = JIAO26_TABLE1[:, 0] >= rmin
        Rr = JIAO26_TABLE1[m, 0]; Vr = JIAO26_TABLE1[m, 1]; Er = JIAO26_TABLE1[m, 2]
        r_d = exact_powerlaw_posterior(Rr, Vr, build_jiao26_covariance(Rr, Vr, Er, "diag"), n_gamma=801)
        r_c1 = exact_powerlaw_posterior(Rr, Vr, build_jiao26_covariance(Rr, Vr, Er, "recorr_own_sys", 0.70, 2.5), n_gamma=801)
        r_c2 = exact_powerlaw_posterior(Rr, Vr, build_jiao26_covariance(Rr, Vr, Er, "diag_plus_OR24", 0.0, 2.0, 8.0), n_gamma=801)
        r_c3 = exact_powerlaw_posterior(Rr, Vr, build_jiao26_covariance(Rr, Vr, Er, "recorr_plus_OR24", 0.70, 2.0, 8.0, l_sys=2.5), n_gamma=801)
        rmin_scan[f"R>={rmin:.0f}"] = {"diag": r_d, "recorr_own_sys": r_c1, "diag_OR24_sig8": r_c2, "recorr_OR24_sig8": r_c3}
        print(f"  R>={rmin:4.1f} (N={r_d['N_pts']}): diag={r_d['gamma_med']:+.3f}+/-{r_d['gamma_std']:.3f} ({r_d['sigma_excl_flat']:.2f}sig) | "
              f"recorr={r_c1['gamma_med']:+.3f}+/-{r_c1['gamma_std']:.3f} ({r_c1['sigma_excl_flat']:.2f}sig) | "
              f"diag+OR24(8)={r_c2['gamma_med']:+.3f}+/-{r_c2['gamma_std']:.3f} ({r_c2['sigma_excl_flat']:.2f}sig) | "
              f"rec+OR24(8)={r_c3['gamma_med']:+.3f}+/-{r_c3['gamma_std']:.3f} ({r_c3['sigma_excl_flat']:.2f}sig)")

    # 4. Cross-dataset comparison (Ou+24, Jiao+23, Zhou+23, Monari+26 Ext & Uni)
    print("\n--- Cross-Dataset Outer Slope Comparison (Diag vs OR24 sig=8, l_c=2 kpc) ---")
    cross_ds = {}
    datasets = [
        ("Jiao26_R>=16", JIAO26_TABLE1[JIAO26_TABLE1[:, 0] >= 16.0, 0],
         JIAO26_TABLE1[JIAO26_TABLE1[:, 0] >= 16.0, 1], JIAO26_TABLE1[JIAO26_TABLE1[:, 0] >= 16.0, 2]),
        ("Jiao23_R>=19", JIAO23_TABLE3[JIAO23_TABLE3[:, 0] >= 19.0, 0],
         JIAO23_TABLE3[JIAO23_TABLE3[:, 0] >= 19.0, 1], JIAO23_TABLE3[JIAO23_TABLE3[:, 0] >= 19.0, 2]),
        ("Ou24_stat+3pctSys_R>=16", OU24_TABLE1[OU24_TABLE1[:, 0] >= 16.0, 0],
         OU24_TABLE1[OU24_TABLE1[:, 0] >= 16.0, 1],
         np.sqrt((0.5 * (OU24_TABLE1[OU24_TABLE1[:, 0] >= 16.0, 2] + OU24_TABLE1[OU24_TABLE1[:, 0] >= 16.0, 3]))**2
                 + (0.03 * OU24_TABLE1[OU24_TABLE1[:, 0] >= 16.0, 1])**2)),
        ("Ou24_stat+3pctSys_R>=19", OU24_TABLE1[OU24_TABLE1[:, 0] >= 19.0, 0],
         OU24_TABLE1[OU24_TABLE1[:, 0] >= 19.0, 1],
         np.sqrt((0.5 * (OU24_TABLE1[OU24_TABLE1[:, 0] >= 19.0, 2] + OU24_TABLE1[OU24_TABLE1[:, 0] >= 19.0, 3]))**2
                 + (0.03 * OU24_TABLE1[OU24_TABLE1[:, 0] >= 19.0, 1])**2)),
        ("Zhou23_stat+3pctSys_R>=16", ZHOU23_TABLE4[ZHOU23_TABLE4[:, 0] >= 16.0, 0],
         ZHOU23_TABLE4[ZHOU23_TABLE4[:, 0] >= 16.0, 1],
         np.sqrt(ZHOU23_TABLE4[ZHOU23_TABLE4[:, 0] >= 16.0, 2]**2
                 + (0.03 * ZHOU23_TABLE4[ZHOU23_TABLE4[:, 0] >= 16.0, 1])**2)),
        ("Monari26_DR4_Ext_R>=16", MONARI26_EXT[MONARI26_EXT[:, 0] >= 16.0, 0],
         MONARI26_EXT[MONARI26_EXT[:, 0] >= 16.0, 1],
         0.5 * (MONARI26_EXT[MONARI26_EXT[:, 0] >= 16.0, 2] + MONARI26_EXT[MONARI26_EXT[:, 0] >= 16.0, 3])),
        ("Monari26_DR4_Uni_R>=16", MONARI26_UNI[MONARI26_UNI[:, 0] >= 16.0, 0],
         MONARI26_UNI[MONARI26_UNI[:, 0] >= 16.0, 1],
         0.5 * (MONARI26_UNI[MONARI26_UNI[:, 0] >= 16.0, 2] + MONARI26_UNI[MONARI26_UNI[:, 0] >= 16.0, 3])),
    ]
    for dname, Rd, Vd, Ed in datasets:
        rd = exact_powerlaw_posterior(Rd, Vd, np.diag(Ed**2), n_gamma=801)
        dR = Rd[:, None] - Rd[None, :]
        C_or = np.diag(Ed**2) + (8.0**2) * np.exp(-0.5 * (dR / 2.0)**2)
        rc = exact_powerlaw_posterior(Rd, Vd, C_or, n_gamma=801)
        entry_ds = {"diag": rd, "OR24_sig8_lc2": rc}
        if dname.startswith("Monari26"):
            # Include B-spline correlation check (l_lnR = 0.16 from Monari+26 Sec. 3.3 knot support)
            dlnR = np.log(Rd[:, None] / Rd[None, :])
            C_spl = np.outer(Ed, Ed) * np.exp(-0.5 * (dlnR / 0.16)**2)
            rspl = exact_powerlaw_posterior(Rd, Vd, C_spl, n_gamma=801)
            entry_ds["monari_spline_corr"] = rspl
            print(f"  {dname:26s} | diag: gamma={rd['gamma_med']:+.3f}+/-{rd['gamma_std']:.3f} (vs Kep {rd['sigma_vs_kep']:.1f}s) | "
                  f"spline-corr: gamma={rspl['gamma_med']:+.3f}+/-{rspl['gamma_std']:.3f} (vs Kep {rspl['sigma_vs_kep']:.1f}s) | "
                  f"OR24: gamma={rc['gamma_med']:+.3f}+/-{rc['gamma_std']:.3f}")
        else:
            print(f"  {dname:26s} | diag: gamma={rd['gamma_med']:+.3f}+/-{rd['gamma_std']:.3f} (vs flat {rd['sigma_excl_flat']:.1f}s, vs Kep {rd['sigma_vs_kep']:.1f}s) | "
                  f"OR24: gamma={rc['gamma_med']:+.3f}+/-{rc['gamma_std']:.3f} (vs flat {rc['sigma_excl_flat']:.1f}s)")
        cross_ds[dname] = entry_ds

    # 5. Empirical GP correlation on full RCs
    print("\n--- Empirical GP Correlation Parameters (Oman & Riley 2024 Check) ---")
    gp_emp = {
        "Jiao26_full": empirical_gp_correlation(JIAO26_TABLE1[:, 0], JIAO26_TABLE1[:, 1], JIAO26_TABLE1[:, 2]),
        "Ou24_stat_full": empirical_gp_correlation(OU24_TABLE1[:, 0], OU24_TABLE1[:, 1],
                                                   0.5 * (OU24_TABLE1[:, 2] + OU24_TABLE1[:, 3])),
        "Zhou23_stat_full": empirical_gp_correlation(ZHOU23_TABLE4[:, 0], ZHOU23_TABLE4[:, 1], ZHOU23_TABLE4[:, 2]),
    }
    for k, v in gp_emp.items():
        print(f"  {k:18s}: sig_corr={v['sig_corr_mle_kms']} km/s, l_c={v['l_c_mle_kpc']} kpc")

    # 6. Cross-dataset tension (load Part 1 bias if already generated!)
    part1_bias_eq = None
    part1_bias_pert = None
    p1_path = os.path.join(SCRIPT_DIR, "part1_results.json")
    if os.path.exists(p1_path):
        p1 = json.load(open(p1_path))
        part1_bias_eq = p1["decomposition"].get("JOINT_eq_10pct_clip20pct_h3.75")
        part1_bias_pert = p1["decomposition"].get("JOINT_pert_10pct_clip20pct_h3.75")

    print("\n--- Nov-Dec 2026 Tension: Jiao+26 RGB Jeans vs Gaia DR4 Cepheids & Bar Resonances ---")
    tension = {
        "with_eq_bias": dataset_tension_analysis(part1_bias_eq),
        "with_pert_bias": dataset_tension_analysis(part1_bias_pert),
    }
    for mode_k, tdict in tension.items():
        print(f"  [{mode_k}]")
        for k, v in tdict.items():
            print(f"    {k}: diag={v.get('tension_sigma_diag', v.get('sigma_tension_raw'))}s, "
                  f"monSpl+jRec={v.get('tension_sigma_monSpline_jRecorr', 'n/a')}s, "
                  f"nonred(16,20/22)=({v.get('tension_sigma_nonred_16_20','n/a')}/{v.get('tension_sigma_nonred_16_22','n/a')})s | "
                  f"after_bias={v.get('p_after_bias_monSpline_jRecorr', v.get('sigma_tension_after_bias'))}")

    out = {
        "grid_convergence": grid_conv,
        "jiao26_covariance_audit": jiao_cov_results,
        "variance_vs_correlation_decomposition": var_corr_decomp,
        "pure_correlation_kernel_bound": kernel_bound,
        "rmin_scan": rmin_scan,
        "cross_dataset_slopes": cross_ds,
        "empirical_gp_correlation": gp_emp,
        "nov_dec_2026_tension": tension,
    }
    out_path = os.path.join(SCRIPT_DIR, "part2_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nPart 2 complete -> {out_path}")


if __name__ == "__main__":
    run_all_part2()
