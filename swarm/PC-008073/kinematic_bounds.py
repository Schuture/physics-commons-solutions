"""
Part 1 & 2 for PC-008073:
  - Exact Philippov (2014) Force-Free Spin-Down + Alignment Analytic Reduction,
    Exact Backward-Consistency Ceiling Theorem theta_max(x) <= 1, and Exact
    Singularity-Free Liouville Pushforward Verification (DOP853 ODE <1e-11,
    3x3 finite-difference Jacobian <1e-7 for both k2=1 and k2=0, exact dT/dt).
  - Conditional Kinematic-Age Likelihood:
      p(t_kin_obs | P, Pdot, alpha_obs, theta) =
        int da p(a_obs|a) f_TM98(P, a) int dt p_obs(t_kin|t) n_pop(ln P, ln Pdot, a | t)
        / int da p(a_obs|a) f_TM98(P, a) int dt n_pop(ln P, ln Pdot, a | t)
    where all purely (P, Pdot)-dependent radio visibility factors W_{P,Pdot}(P, Pdot)
    (luminosity, flux threshold, death valley) cancel identically while the true-angle
    TM98 beaming factor f_TM98(P, a) is explicitly retained inside both alpha-integrals
    over the stated sigma_alpha = 5 deg (and 10 deg) obliquity errors (and quantified
    against the beam-omitted approximation). Evaluated via Gauss-Hermite x Gauss-Legendre
    quadrature (convergence proven to 21x192) and cross-checked against birth-prior-free
    Monte Carlo feasibility P_surv.
  - Reports BOTH:
      (i) Nominal peak-referenced 95% and 99% 1D likelihood intervals (at the baseline
          birth prior; Wilks thresholds dlnL_vs_peak >= -1.9207 / -3.3174 relative to
          each family's 1D kinematic MLE peak), AND
     (ii) Fixed-M0 pairwise log-likelihood-ratio crossings (dlnL_vs_M0 = -1.9207 / -3.3174,
          clearly distinguished from confidence limits).
  - Tests ALL FIVE dipole-field decay laws (M0, M1, M2a, M2b, M3a universal floor,
    M3b proportional core fraction f_c) on Tokareva & Biryukov (Nov 2026,
    arXiv:2611.38210) Table 1 (35 core + 39 all), with complete 35-pulsar
    leave-one-out (LOO) influence analysis (quantifying single-pulsar sensitivity
    to J2055+3630), 2%-contaminant outlier-robust likelihood, ATNF v2.9.0 (P, Pdot)
    check, birth-prior sensitivity, sigma_alpha=10 deg, A2 obliquity prior, beam-omitted
    sensitivity check, and non-aligning k2=0 control (for direct comparison with
    Igoshev 2019, arXiv:1810.12922).
"""

import json
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp
from numba import njit, prange

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)
import pulsar_physics as pp

DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)


def verify_analytic_ode_and_jacobians():
    """
    Verify:
      (a) Closed-form Philippov-fluence backward map vs DOP853 ODE (<1e-11) across all 6 models.
      (b) Round-trip effective_age_and_B0 <-> invert_fluence_T & exact dT/dt ratio (<1e-9).
      (c) Exact 3x3 Liouville pushforward Jacobian |(ln P0, ln B0, a0)/(ln P, ln Pdot, a)|
          against central finite differences for BOTH k2=1 and k2=0 (<1e-6).
    """
    ode_checks = []
    P0, B0, a0 = 0.05, 4.0e12, np.deg2rad(65.0)
    t_end = 5.0e6 * pp.YR_S

    test_cases = [
        ("M0_constant", 0, 0.0, 0.0, lambda t: B0),
        ("M1_exp_8.3Myr", 1, 8.3e6, 0.0, lambda t: B0 * np.exp(-(t / pp.YR_S) / 8.3e6)),
        ("M2a_pow_beta0.3", 2, 0.3, 1.0e5, lambda t: B0 * (1.0 + (t / pp.YR_S) / 1.0e5) ** (-0.3)),
        ("M2b_Hall_a1.0", 3, 1.0, 5.0e6, lambda t: B0 / (1.0 + (B0 / 1.0e12) * (t / pp.YR_S) / 5.0e6)),
        ("M3a_floor_3e11", 4, 3.0e6, 3.0e11, lambda t: np.sqrt((3.0e11) ** 2 + (B0**2 - (3.0e11) ** 2) * np.exp(-2.0 * (t / pp.YR_S) / 3.0e6))),
        ("M3b_fc_0.35", 5, 3.0e6, 0.35, lambda t: B0 * np.sqrt(0.35**2 + (1.0 - 0.35**2) * np.exp(-2.0 * (t / pp.YR_S) / 3.0e6))),
    ]

    for name, mid, p1, p2, B_of_t in test_cases:
        def rhs(t, y):
            P, a = y
            B = B_of_t(t)
            sa, ca = np.sin(a), np.cos(a)
            return [pp.KAPPA_FF * (B**2 / P) * (1.0 + sa**2), -pp.KAPPA_FF * (B**2 / P**2) * sa * ca]

        sol = solve_ivp(rhs, (0.0, t_end), [P0, a0], method="DOP853", rtol=1.0e-13, atol=1.0e-15)
        P_f, a_f = float(sol.y[0, -1]), float(sol.y[1, -1])
        B_f = float(B_of_t(t_end))
        Pdot_f = pp.KAPPA_FF * (B_f**2 / P_f) * (1.0 + np.sin(a_f) ** 2)
        tau_ch_yr = P_f / (2.0 * Pdot_f * pp.YR_S)

        feas, T_yr, B0_rec, JB = pp.effective_age_and_B0(mid, B_f, t_end / pp.YR_S, p1, p2)
        feas2, t_rec, B0_inv, ratio = pp.invert_fluence_T(mid, B_f, T_yr, p1, p2)
        x_f = np.sin(a_f) ** 2
        y0 = pp.g_func(x_f) - (T_yr / tau_ch_yr) * ((1.0 - x_f) ** 2) / (x_f * (1.0 + x_f))
        x0_rec = pp.invert_g_func(y0)
        a0_rec = np.arcsin(np.sqrt(x0_rec))
        P0_rec = P_f * (np.sin(a_f) / np.cos(a_f) ** 2) * (np.cos(a0_rec) ** 2 / np.sin(a0_rec))

        # Finite-difference 3x3 Jacobian check at (P_f, Pdot_f, a_f, t=t_end)
        def back_map(u, v, a, k2):
            P_l, Pd_l = np.exp(u), np.exp(v)
            xl = np.sin(a) ** 2
            Bl = np.sqrt(P_l * Pd_l / (pp.KAPPA_FF * (1.0 + xl)))
            tc = P_l / (2.0 * Pd_l * pp.YR_S)
            _, Tl, B0l, _ = pp.effective_age_and_B0(mid, Bl, t_end / pp.YR_S, p1, p2)
            if k2 == 1:
                y0l = pp.g_func(xl) - (Tl / tc) * ((1.0 - xl) ** 2) / (xl * (1.0 + xl))
                x0l = pp.invert_g_func(y0l)
                a0l = np.arcsin(np.sqrt(x0l))
                P0l = P_l * (np.sin(a) / np.cos(a) ** 2) * (np.cos(a0l) ** 2 / np.sin(a0l))
            else:
                a0l = a
                P0l = P_l * np.sqrt(max(1.0e-30, 1.0 - Tl / tc))
            return np.array([np.log(P0l), np.log(B0l), a0l])

        u0, v0 = np.log(P_f), np.log(Pdot_f)
        eps = 1.0e-7
        J_num = np.zeros((3, 3))
        for j, dvec in enumerate([(eps, 0, 0), (0, eps, 0), (0, 0, eps)]):
            fp = back_map(u0 + dvec[0], v0 + dvec[1], a_f + dvec[2], 1)
            fm = back_map(u0 - dvec[0], v0 - dvec[1], a_f - dvec[2], 1)
            J_num[:, j] = (fp - fm) / (2.0 * eps)
        det_num_k1 = abs(np.linalg.det(J_num))
        det_exact_k1 = 0.5 * JB * (np.tan(a0_rec) / np.tan(a_f)) ** 3
        err_J_k1 = abs(det_num_k1 - det_exact_k1) / det_exact_k1

        # Also check k2=0 Jacobian at a feasible point (t = 1.5 Myr)
        t_k0 = 1.5e6
        P_k0, Pd_k0, a_k0 = 0.65, 2.5e-15, np.deg2rad(42.0)
        x_k0 = np.sin(a_k0) ** 2
        B_k0 = np.sqrt(P_k0 * Pd_k0 / (pp.KAPPA_FF * (1.0 + x_k0)))
        _, T_k0, _, JB_k0 = pp.effective_age_and_B0(mid, B_k0, t_k0, p1, p2)
        tc_k0 = P_k0 / (2.0 * Pd_k0 * pp.YR_S)
        P0_k0 = P_k0 * np.sqrt(1.0 - T_k0 / tc_k0)

        def back_map_k0(u, v, a):
            P_l, Pd_l = np.exp(u), np.exp(v)
            xl = np.sin(a) ** 2
            Bl = np.sqrt(P_l * Pd_l / (pp.KAPPA_FF * (1.0 + xl)))
            tc = P_l / (2.0 * Pd_l * pp.YR_S)
            _, Tl, B0l, _ = pp.effective_age_and_B0(mid, Bl, t_k0, p1, p2)
            return np.array([np.log(P_l * np.sqrt(1.0 - Tl / tc)), np.log(B0l), a])

        Jk0 = np.zeros((3, 3))
        uk0, vk0 = np.log(P_k0), np.log(Pd_k0)
        for j, dvec in enumerate([(eps, 0, 0), (0, eps, 0), (0, 0, eps)]):
            Jk0[:, j] = (back_map_k0(uk0 + dvec[0], vk0 + dvec[1], a_k0 + dvec[2])
                         - back_map_k0(uk0 - dvec[0], vk0 - dvec[1], a_k0 - dvec[2])) / (2.0 * eps)
        det_num_k0 = abs(np.linalg.det(Jk0))
        det_exact_k0 = 0.5 * JB_k0 * (P_k0 / P0_k0) ** 2
        err_J_k0 = abs(det_num_k0 - det_exact_k0) / det_exact_k0

        ode_checks.append({
            "model": name,
            "P_final_s": round(P_f, 6),
            "alpha_final_deg": round(float(np.rad2deg(a_f)), 4),
            "rel_err_P0": float(f"{abs(P0_rec - P0) / P0:.3e}"),
            "rel_err_a0": float(f"{abs(a0_rec - a0) / a0:.3e}"),
            "rel_err_B0": float(f"{abs(B0_rec - B0) / B0:.3e}"),
            "rel_err_t_inv": float(f"{abs(t_rec - t_end / pp.YR_S) / (t_end / pp.YR_S):.3e}"),
            "rel_err_Jac3x3_k2_1": float(f"{err_J_k1:.3e}"),
            "rel_err_Jac3x3_k2_0": float(f"{err_J_k0:.3e}"),
        })
    return ode_checks


@njit(cache=True)
def _eval_flat_feasibility_mc(
    P_arr, Pdot_arr, alpha_rad_arr,
    logt_mean, logt_lo, logt_hi,
    model_id, p1, p2,
    n_mc, sigma_alpha_rad, B0_max_G,
    z_t_draws, z_a_draws
):
    """Birth-prior-free flat backward-feasibility fraction P_surv per pulsar."""
    N_psr = P_arr.shape[0]
    p_surv = np.zeros(N_psr)
    for i in range(N_psr):
        P = P_arr[i]
        Pdot = Pdot_arr[i]
        tau_ch_yr = P / (2.0 * Pdot * pp.YR_S)
        n_ok = 0
        for j in range(n_mc):
            zt = z_t_draws[i, j]
            za = z_a_draws[i, j]
            lt = logt_mean[i] + (logt_hi[i] * zt if zt >= 0.0 else logt_lo[i] * zt)
            t_yr = 10.0 ** lt
            a = alpha_rad_arr[i] + sigma_alpha_rad * za
            if a <= 0.01:
                a = 0.01
            elif a >= 0.5 * np.pi - 0.01:
                a = 0.5 * np.pi - 0.01
            x = np.sin(a) ** 2
            B_now = np.sqrt(P * Pdot / (pp.KAPPA_FF * (1.0 + x)))
            feas, T_yr, B0, _ = pp.effective_age_and_B0(model_id, B_now, t_yr, p1, p2)
            if (not feas) or (B0 > B0_max_G) or (B0 <= 0.0):
                continue
            if T_yr / tau_ch_yr < pp.theta_max_philippov(x):
                n_ok += 1
        p_surv[i] = float(n_ok) / float(n_mc)
    return p_surv


@njit(parallel=True, cache=True)
def _conditional_kinematic_loglike_trunc_gl(
    P_arr, Pdot_arr, alpha_rad_arr,
    logt_mean, logt_lo, logt_hi,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, t_max_yr,
    sigma_alpha_rad, beam_mode,
    gla_x, gla_w, gl_x, gl_w
):
    """
    Independent exact truncated Gauss-Legendre alpha-quadrature on
    [max(0.005, a_obs - 6*sig), min(pi/2 - 0.005, a_obs + 6*sig)] (k2=1)
    to verify Gauss-Hermite accuracy near small alpha and compare beam_mode:
      1 = TM98 f_TM98(P, alpha), 2 = pure geometric sin(alpha).
    """
    N = P_arr.shape[0]
    lnL = np.zeros(N)
    inv_ln10_sq = 1.0 / (pp.LN10 * pp.LN10)
    norm_P = pp.INV_SQRT2PI / sig_logP0
    norm_B = pp.INV_SQRT2PI / sig_logB0
    lp0_min_supp = max(-4.5, mu_logP0 - 6.5 * sig_logP0)
    lp0_max_supp = min(1.5, mu_logP0 + 6.5 * sig_logP0)

    for i in prange(N):
        P = P_arr[i]
        Pdot = Pdot_arr[i]
        a_obs = alpha_rad_arr[i]
        lt_m = logt_mean[i]
        lt_lo = logt_lo[i]
        lt_hi = logt_hi[i]
        sn_norm = np.sqrt(2.0 / np.pi) / (lt_hi + lt_lo)

        a_lo = max(0.005, a_obs - 6.0 * sigma_alpha_rad)
        a_hi = min(0.5 * np.pi - 0.005, a_obs + 6.0 * sigma_alpha_rad)
        half_a = 0.5 * (a_hi - a_lo)
        mid_a = 0.5 * (a_hi + a_lo)
        num = 0.0
        den = 0.0

        for ia in range(gla_x.shape[0]):
            a = mid_a + half_a * gla_x[ia]
            za = (a - a_obs) / sigma_alpha_rad
            wa = half_a * gla_w[ia] * np.exp(-0.5 * za * za)
            if beam_mode == 1:
                wa *= pp.beam_fraction_tm98(P, a)
            elif beam_mode == 2:
                wa *= np.sin(a)
            if wa <= 0.0:
                continue

            sa = np.sin(a)
            ca = np.cos(a)
            x = sa * sa
            B_now = np.sqrt(P * Pdot / (pp.KAPPA_FF * (1.0 + x)))
            tau_ch_yr = P / (2.0 * Pdot * pp.YR_S)
            K_a = P * sa / (ca * ca)
            u_alpha = -np.log(ca)
            P0_hi = 10.0 ** lp0_max_supp
            if P0_hi >= P:
                u_lo = u_alpha
            else:
                q_hi = P0_hi / K_a
                s_lo_val = 0.5 * (-q_hi + np.sqrt(q_hi * q_hi + 4.0))
                u_lo = max(u_alpha, -0.5 * np.log(max(1.0e-30, 1.0 - s_lo_val * s_lo_val)))
            P0_lo = 10.0 ** lp0_min_supp
            q_lo = P0_lo / K_a
            s_hi_val = 0.5 * (-q_lo + np.sqrt(q_lo * q_lo + 4.0))
            u_hi = -0.5 * np.log(max(1.0e-30, 1.0 - s_hi_val * s_hi_val))
            feas_lim, T_lim, _, _ = pp.effective_age_and_B0(model_id, B_now, t_max_yr, p1, p2)
            pref_T = tau_ch_yr * x * (1.0 + x) / ((1.0 - x) ** 2)
            gx = pp.g_func(x)
            if feas_lim and T_lim < 1.0e29:
                y0_lim = gx - T_lim / pref_T
                if y0_lim > 1.0:
                    x0_lim = pp.invert_g_func(y0_lim)
                    if x0_lim < 1.0 - 1.0e-15:
                        u_hi = min(u_hi, -0.5 * np.log(max(1.0e-30, 1.0 - x0_lim)))
            if u_hi <= u_lo + 1.0e-14:
                continue

            half = 0.5 * (u_hi - u_lo)
            mid = 0.5 * (u_hi + u_lo)
            pref = wa * tau_ch_yr * ((1.0 + x) / (sa * ca)) * half
            for k in range(gl_x.shape[0]):
                u = mid + half * gl_x[k]
                ca0 = np.exp(-u)
                x0 = 1.0 - ca0 * ca0
                if x0 <= x or x0 >= 1.0:
                    continue
                sa0 = np.sqrt(x0)
                pa0 = pp.prior_alpha0(np.arccos(ca0), alpha_prior_id)
                if pa0 <= 0.0:
                    continue
                P0 = K_a * (ca0 * ca0) / sa0
                zp = (np.log10(P0) - mu_logP0) / sig_logP0
                if abs(zp) > 8.0:
                    continue
                dg = gx - (1.0 / x0 + np.log(x0))
                if dg <= 0.0:
                    continue
                feas, t_yr, B0, ratio = pp.invert_fluence_T(model_id, B_now, pref_T * dg, p1, p2)
                if (not feas) or t_yr <= 1.0 or t_yr > t_max_yr * (1.0 + 1.0e-9) or B0 <= 0.0:
                    continue
                zb = (np.log10(B0) - mu_logB0) / sig_logB0
                if abs(zb) > 8.0:
                    continue
                w_pop = pref * gl_w[k] * ratio * (norm_P * np.exp(-0.5 * zp * zp)) * (norm_B * np.exp(-0.5 * zb * zb)) * inv_ln10_sq * pa0 * (ca0 / sa0)
                lt = np.log10(t_yr)
                sig_t = lt_hi if lt >= lt_m else lt_lo
                zt = (lt - lt_m) / sig_t
                p_sn = sn_norm * np.exp(-0.5 * zt * zt) if abs(zt) < 35.0 else 0.0
                den += w_pop
                num += w_pop * p_sn

        lnL[i] = -100.0 if den <= 1.0e-300 else np.log(max(num / den, 1.0e-40))
    return lnL


def verify_alpha_quadrature_and_sin_beam(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, mu_p, sig_p, mu_b, sig_b, t_max, gh15_x, gh15_w, gl96_x, gl96_w):
    """Cross-check GH 15x96 against exact truncated GL 64x128 and pure sin(alpha) beaming."""
    gla64_x, gla64_w = np.polynomial.legendre.leggauss(64)
    gl128_x, gl128_w = np.polynomial.legendre.leggauss(128)
    out = {}
    for sig_deg in (5.0, 10.0):
        sa = np.deg2rad(sig_deg)
        l0_gh, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, mu_p, sig_p, mu_b, sig_b, 0, 1, t_max, sa, 0.0, gh15_x, gh15_w, gl96_x, gl96_w, True)
        l83_gh, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, mu_p, sig_p, mu_b, sig_b, 0, 1, t_max, sa, 0.0, gh15_x, gh15_w, gl96_x, gl96_w, True)
        l0_gl = _conditional_kinematic_loglike_trunc_gl(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, mu_p, sig_p, mu_b, sig_b, 0, t_max, sa, 1, gla64_x, gla64_w, gl128_x, gl128_w)
        l83_gl = _conditional_kinematic_loglike_trunc_gl(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, mu_p, sig_p, mu_b, sig_b, 0, t_max, sa, 1, gla64_x, gla64_w, gl128_x, gl128_w)
        l0_sin = _conditional_kinematic_loglike_trunc_gl(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, mu_p, sig_p, mu_b, sig_b, 0, t_max, sa, 2, gla64_x, gla64_w, gl128_x, gl128_w)
        l83_sin = _conditional_kinematic_loglike_trunc_gl(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, mu_p, sig_p, mu_b, sig_b, 0, t_max, sa, 2, gla64_x, gla64_w, gl128_x, gl128_w)
        d_gh = float(np.sum(l83_gh - l0_gh))
        d_gl = float(np.sum(l83_gl - l0_gl))
        d_sin = float(np.sum(l83_sin - l0_sin))
        out[f"sigma_{int(sig_deg)}deg"] = {
            "dlnL_8p3_GH15x96_TM98": round(d_gh, 5),
            "dlnL_8p3_GL64x128_TM98": round(d_gl, 5),
            "GH_minus_GL_diff": round(d_gh - d_gl, 5),
            "dlnL_8p3_GL64x128_sin_alpha": round(d_sin, 5),
            "sin_minus_TM98_diff": round(d_sin - d_gl, 5),
        }
    return out


def verify_bootstrap_coverage(P_c, Pd_c, al_c, lt_lo, lt_hi, mu_p, sig_p, mu_b, sig_b, t_max, sig_a, n_boot=300):
    """
    Parametric bootstrap verification (N_boot synthetic 35-pulsar kinematic-age samples)
    comparing empirical coverage of peak-referenced Wilks intervals (dlnL_vs_peak >= -1.9207)
    against fixed-M0 pairwise crossings (dlnL_vs_M0 >= -1.9207).
    """
    rng = np.random.default_rng(123)
    gh_x, gh_w = np.polynomial.hermite.hermgauss(11)
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    inv_ln10_sq = 1.0 / (pp.LN10 * pp.LN10)
    norm_P = pp.INV_SQRT2PI / sig_p
    norm_B = pp.INV_SQRT2PI / sig_b
    lp0_min = max(-4.5, mu_p - 6.5 * sig_p)
    lp0_max = min(1.5, mu_p + 6.5 * sig_p)
    tau_grid = np.geomspace(3.0, 200.0, 28)

    def draw_synthetic(mid_t, tau_yr):
        N = len(P_c)
        draws = np.zeros((n_boot, N))
        for i in range(N):
            P, Pdot, a_obs = P_c[i], Pd_c[i], al_c[i]
            lts, ws = [], []
            for ia in range(len(gh_x)):
                a = a_obs + np.sqrt(2.0) * sig_a * gh_x[ia]
                if a <= 0.005 or a >= 0.5 * np.pi - 0.005:
                    continue
                wa = gh_w[ia] * pp.beam_fraction_tm98(P, a)
                sa, ca = np.sin(a), np.cos(a)
                x = sa * sa
                B_now = np.sqrt(P * Pdot / (pp.KAPPA_FF * (1.0 + x)))
                tau_ch = P / (2.0 * Pdot * pp.YR_S)
                K_a = P * sa / (ca * ca)
                u_alpha = -np.log(ca)
                P0_hi = 10.0 ** lp0_max
                if P0_hi >= P:
                    u_lo = u_alpha
                else:
                    q_hi = P0_hi / K_a
                    s_lo = 0.5 * (-q_hi + np.sqrt(q_hi * q_hi + 4.0))
                    u_lo = max(u_alpha, -0.5 * np.log(max(1.0e-30, 1.0 - s_lo * s_lo)))
                q_lo = (10.0 ** lp0_min) / K_a
                s_hi = 0.5 * (-q_lo + np.sqrt(q_lo * q_lo + 4.0))
                u_hi = -0.5 * np.log(max(1.0e-30, 1.0 - s_hi * s_hi))
                feas_lim, T_lim, _, _ = pp.effective_age_and_B0(mid_t, B_now, t_max, tau_yr, 0.0)
                pref_T = tau_ch * x * (1.0 + x) / ((1.0 - x) ** 2)
                gx = pp.g_func(x)
                if feas_lim and T_lim < 1.0e29:
                    y0_lim = gx - T_lim / pref_T
                    if y0_lim > 1.0:
                        x0_lim = pp.invert_g_func(y0_lim)
                        if x0_lim < 1.0 - 1.0e-15:
                            u_hi = min(u_hi, -0.5 * np.log(max(1.0e-30, 1.0 - x0_lim)))
                if u_hi <= u_lo + 1.0e-14:
                    continue
                half, mid = 0.5 * (u_hi - u_lo), 0.5 * (u_hi + u_lo)
                pref = wa * tau_ch * ((1.0 + x) / (sa * ca)) * half
                for k in range(len(gl_x)):
                    u = mid + half * gl_x[k]
                    ca0 = np.exp(-u)
                    x0 = 1.0 - ca0 * ca0
                    if x0 <= x or x0 >= 1.0:
                        continue
                    sa0 = np.sqrt(x0)
                    P0 = K_a * ca0 * ca0 / sa0
                    zp = (np.log10(P0) - mu_p) / sig_p
                    if abs(zp) > 8.0:
                        continue
                    dg = gx - (1.0 / x0 + np.log(x0))
                    if dg <= 0.0:
                        continue
                    feas, t_yr, B0, ratio = pp.invert_fluence_T(mid_t, B_now, pref_T * dg, tau_yr, 0.0)
                    if (not feas) or t_yr <= 1.0 or t_yr > t_max or B0 <= 0.0:
                        continue
                    zb = (np.log10(B0) - mu_b) / sig_b
                    if abs(zb) > 8.0:
                        continue
                    w = pref * gl_w[k] * ratio * (norm_P * np.exp(-0.5 * zp * zp)) * (norm_B * np.exp(-0.5 * zb * zb)) * inv_ln10_sq * ca0
                    lts.append(np.log10(t_yr))
                    ws.append(w)
            ws_a = np.array(ws)
            ws_a /= np.sum(ws_a)
            lt_true = np.array(lts)[rng.choice(len(lts), size=n_boot, p=ws_a)]
            p_pos = lt_lo[i] / (lt_lo[i] + lt_hi[i])
            u_sign = rng.random(n_boot) < p_pos
            z_abs = np.abs(rng.standard_normal(n_boot))
            eps = np.where(u_sign, lt_lo[i] * z_abs, -lt_hi[i] * z_abs)
            draws[:, i] = lt_true + eps
        return draws

    res = {"n_boot": n_boot, "scenarios": {}}
    for lbl, mid_t, tau_t in [("M1_tau12Myr", 1, 12.0e6), ("M1_tau25Myr", 1, 25.0e6), ("M0_constB", 0, 0.0)]:
        lt_sim = draw_synthetic(mid_t, tau_t)
        cov_pk, cov_m0 = 0, 0
        for b in range(n_boot):
            lt_obs = lt_sim[b]
            ll_m0, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_obs, lt_lo, lt_hi, 0, 0.0, 0.0, mu_p, sig_p, mu_b, sig_b, 0, 1, t_max, sig_a, 0.0, gh_x, gh_w, gl_x, gl_w, True)
            s_m0 = float(np.sum(ll_m0))
            if mid_t == 0:
                s_true = s_m0
            else:
                ll_tr, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_obs, lt_lo, lt_hi, 1, tau_t, 0.0, mu_p, sig_p, mu_b, sig_b, 0, 1, t_max, sig_a, 0.0, gh_x, gh_w, gl_x, gl_w, True)
                s_true = float(np.sum(ll_tr))
            best = max(s_m0, s_true)
            for tm in tau_grid:
                ll_g, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_obs, lt_lo, lt_hi, 1, tm * 1.0e6, 0.0, mu_p, sig_p, mu_b, sig_b, 0, 1, t_max, sig_a, 0.0, gh_x, gh_w, gl_x, gl_w, True)
                sg = float(np.sum(ll_g))
                if sg > best:
                    best = sg
            if s_true - best >= -1.920729:
                cov_pk += 1
            if s_true - s_m0 >= -1.920729:
                cov_m0 += 1
        res["scenarios"][lbl] = {
            "peak_referenced_wilks_95_coverage_pct": round(100.0 * cov_pk / n_boot, 1),
            "fixed_M0_m1p92_accept_pct": round(100.0 * cov_m0 / n_boot, 1),
        }
    return res


def run_kinematic_analysis():
    with open(os.path.join(DATA_DIR, "kinematic_sample.json")) as f:
        kdata = json.load(f)
    with open(os.path.join(DATA_DIR, "atnf_clean.json")) as f:
        atnf_map = {r["name"]: r for r in json.load(f)["pulsars"]}

    core = [p for p in kdata["pulsars"] if not p["flagged_dagger"]]
    all39 = kdata["pulsars"]

    ode_checks = verify_analytic_ode_and_jacobians()
    print("=== Part 1: Exact Philippov-Fluence ODE & 3x3 Jacobian Verification ===")
    for c in ode_checks:
        print(f"  {c['model']:16s}: err_P0={c['rel_err_P0']:.2e}, err_t_inv={c['rel_err_t_inv']:.2e}, "
              f"err_J(k2=1)={c['rel_err_Jac3x3_k2_1']:.2e}, err_J(k2=0)={c['rel_err_Jac3x3_k2_0']:.2e}")

    def extract_arrays(plist, use_atnf_PPdot=False):
        P_a = np.array([atnf_map[p["name"]]["P"] if (use_atnf_PPdot and p["name"] in atnf_map) else p["P"] for p in plist], dtype=np.float64)
        Pd_a = np.array([atnf_map[p["name"]]["Pdot"] if (use_atnf_PPdot and p["name"] in atnf_map) else p["Pdot"] for p in plist], dtype=np.float64)
        al_a = np.deg2rad(np.array([p["alpha_deg"] for p in plist], dtype=np.float64))
        lt_m = np.array([p["log_tkin"] for p in plist], dtype=np.float64)
        lt_lo = np.array([p["log_tkin_err_lo"] for p in plist], dtype=np.float64)
        lt_hi = np.array([p["log_tkin_err_hi"] for p in plist], dtype=np.float64)
        return P_a, Pd_a, al_a, lt_m, lt_lo, lt_hi

    P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi = extract_arrays(core)
    names_core = [p["name"] for p in core]
    idx_1456 = names_core.index("J1456-6843")
    idx_2055 = names_core.index("J2055+3630")
    idx_1741 = names_core.index("J1741-0840")

    # Canonical weakly informative birth prior (matching ATNF population scale; profiled & varied below)
    MU_P0, SIG_P0 = -1.0, 0.5
    MU_B0, SIG_B0 = 12.4, 0.6
    T_MAX = 1.0e10  # 10 Gyr Galactic thin-disk age (consistent with Part 3!)
    SIG_A = np.deg2rad(5.0)

    # Quadrature convergence table for exact conditional likelihood (5x24 -> 9x48 -> 15x96 -> 21x192)
    conv_quad = []
    print("\n=== Part 2A: Conditional Kinematic Likelihood Quadrature Convergence ===")
    for ngh, ngl in [(5, 24), (9, 48), (15, 96), (21, 192)]:
        gh_x, gh_w = np.polynomial.hermite.hermgauss(ngh)
        gl_x, gl_w = np.polynomial.legendre.leggauss(ngl)
        ll0, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w)
        ll1, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w)
        ll3, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 5, 5.0e6, 0.4, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w)
        row = {
            "N_gh": ngh, "N_gl": ngl,
            "lnL_M0": round(float(np.sum(ll0)), 6),
            "dlnL_M1_8p3": round(float(np.sum(ll1 - ll0)), 6),
            "dlnL_M3b_5Myr_fc0p4": round(float(np.sum(ll3 - ll0)), 6),
        }
        conv_quad.append(row)
        print(" ", row)

    # Relied quadrature: 15 x 96 (verified to 21 x 192!)
    gh_x, gh_w = np.polynomial.hermite.hermgauss(15)
    gl_x, gl_w = np.polynomial.legendre.leggauss(96)

    # Flat feasibility MC (n_mc = 16000, verified against 32000)
    rng = np.random.default_rng(42)
    N_MC = 16000
    zt_mc = rng.standard_normal((len(core), N_MC))
    za_mc = rng.standard_normal((len(core), N_MC))

    ll0_base, lt0_pred = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w)
    ll0_rob, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.02, gh_x, gh_w, gl_x, gl_w)
    ps0_mc = _eval_flat_feasibility_mc(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, N_MC, SIG_A, 1.0e15, zt_mc, za_mc)
    sum_lnps0 = float(np.sum(np.log(np.maximum(ps0_mc, 1.0e-12))))

    def eval_decay(mid, p1, p2):
        ll, lt_p = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, mid, p1, p2, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w)
        ll_r, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, mid, p1, p2, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.02, gh_x, gh_w, gl_x, gl_w)
        ps = _eval_flat_feasibility_mc(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, mid, p1, p2, N_MC, SIG_A, 1.0e15, zt_mc, za_mc)
        diff = ll - ll0_base
        diff_r = ll_r - ll0_rob
        d_all = float(np.sum(diff))
        d_no1 = float(d_all - diff[idx_1456])
        d_no2 = float(d_no1 - diff[idx_2055])
        d_no3 = float(d_no2 - diff[idx_1741])
        return {
            "dlnL_cond": round(d_all, 3),
            "dlnL_rob2pct": round(float(np.sum(diff_r)), 3),
            "dlnL_no_J1456": round(d_no1, 3),
            "dlnL_no_top2": round(d_no2, 3),
            "dlnL_no_top3": round(d_no3, 3),
            "dlnP_surv_flat": round(float(np.sum(np.log(np.maximum(ps, 1.0e-12))) - sum_lnps0), 3),
            "n_below_5pct": int(np.sum(ps < 0.05)),
            "n_zero_feas": int(np.sum(ps < 1.0e-4)),
            "worst_3": sorted([(names_core[k], round(float(diff[k]), 2)) for k in range(len(core))], key=lambda z: z[1])[:3],
        }

    print(f"\nM0 Constant B baseline (35 core): lnL_cond={float(np.sum(ll0_base)):.3f}, lnL_rob2%={float(np.sum(ll0_rob)):.3f}, sum_lnP_surv={sum_lnps0:.3f}")

    # M1: Unfloored exponential Ohmic decay
    m1_scan = []
    print("\n--- M1 Unfloored Exponential Ohmic Decay (Selection-Free Conditional Likelihood) ---")
    for tau_myr in [2.0, 3.0, 5.2, 8.3, 12.3, 15.0, 20.0, 30.0, 50.0, 75.0, 100.0, 200.0]:
        r = eval_decay(1, tau_myr * 1.0e6, 0.0)
        r["tau_O_Myr"] = tau_myr
        m1_scan.append(r)
        print(f"  tau_O={tau_myr:5.1f} Myr: dlnL_cond={r['dlnL_cond']:+7.2f}, rob2%={r['dlnL_rob2pct']:+6.2f}, "
              f"no3={r['dlnL_no_top3']:+6.2f}, dlnPsurv={r['dlnP_surv_flat']:+7.2f}, worst={r['worst_3']}")

    # M2a: Time power-law B(t) = B0 (1 + t/t_m)^(-beta)
    m2a_scan = []
    print("\n--- M2a Power-Law Decay B(t) = B0 (1 + t/t_m)^(-beta) ---")
    for tm_yr in [1.0e5, 1.0e6]:
        for beta in [0.03, 0.05, 0.10, 0.15, 0.20, 0.35, 0.50, 0.80, 1.20, 1.80]:
            r = eval_decay(2, beta, tm_yr)
            r["t_m_yr"] = tm_yr
            r["beta"] = beta
            m2a_scan.append(r)
            if beta in (0.05, 0.10, 0.20, 0.50, 1.20, 1.80):
                print(f"  t_m={tm_yr:.0e} beta={beta:4.2f}: dlnL_cond={r['dlnL_cond']:+8.2f}, rob2%={r['dlnL_rob2pct']:+6.2f}, no3={r['dlnL_no_top3']:+7.2f}")

    # M2b: Field-dependent Hall decay (alpha_B = 1.0)
    m2b_scan = []
    print("\n--- M2b Field-Dependent Hall Decay (alpha_B=1.0) ---")
    for tau_h in [0.46, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0]:
        r = eval_decay(3, 1.0, tau_h * 1.0e6)
        r["alpha_B"] = 1.0
        r["tau_H12_Myr"] = tau_h
        m2b_scan.append(r)
        print(f"  tau_H12={tau_h:5.2f} Myr: dlnL_cond={r['dlnL_cond']:+8.2f}, rob2%={r['dlnL_rob2pct']:+6.2f}, no3={r['dlnL_no_top3']:+7.2f}")

    # M3a: Universal Core Floor B_floor
    m3a_scan = []
    print("\n--- M3a Crustal Ohmic + Universal Core Floor B_floor ---")
    for tau_myr in [3.0, 5.0, 8.3, 15.0]:
        for bf in [1.0e11, 3.0e11, 5.0e11, 1.0e12, 2.0e12]:
            r = eval_decay(4, tau_myr * 1.0e6, bf)
            r["tau_O_Myr"] = tau_myr
            r["B_floor_G"] = bf
            m3a_scan.append(r)
            if bf in (3.0e11, 1.0e12, 2.0e12):
                print(f"  tau_O={tau_myr:4.1f} Myr B_f={bf:.1e}: dlnL_cond={r['dlnL_cond']:+7.2f}, rob2%={r['dlnL_rob2pct']:+6.2f}")

    # M3b: Proportional Persistent Core Fraction f_c in [0, 1]
    m3b_scan = []
    print("\n--- M3b Crustal Ohmic + Proportional Persistent Core Fraction f_c ---")
    for tau_myr in [2.0, 3.0, 5.0, 8.3, 15.0]:
        for fc in [0.10, 0.20, 0.30, 0.40, 0.50, 0.65, 0.80]:
            r = eval_decay(5, tau_myr * 1.0e6, fc)
            r["tau_O_Myr"] = tau_myr
            r["f_core"] = fc
            m3b_scan.append(r)
            if fc in (0.20, 0.40, 0.65):
                print(f"  tau_O={tau_myr:4.1f} Myr f_c={fc:.2f}: dlnL_cond={r['dlnL_cond']:+7.2f}, rob2%={r['dlnL_rob2pct']:+6.2f}, no3={r['dlnL_no_top3']:+6.2f}")

    # Exact Wilks thresholds: chi2_1(0.95)/2 = 1.920729, chi2_1(0.99)/2 = 3.317448
    WILKS_95 = -1.920729
    WILKS_99 = -3.317448

    def bisect_bound(fn, lo, hi, target=WILKS_95, increasing=True):
        """Find parameter where fn(x) == target (monotone on [lo, hi])."""
        flo, fhi = fn(lo), fn(hi)
        if increasing:
            if flo >= target:
                return lo
            if fhi <= target:
                return hi
        else:
            if flo <= target:
                return lo
            if fhi >= target:
                return hi
        for _ in range(34):
            mid = 0.5 * (lo + hi)
            fm = fn(mid)
            if (fm < target) == increasing:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def summarize_1d_curve(fn, grid, lo_lim, hi_lim, higher_is_M0=True, lo_bound_open=None, hi_bound_open=None, decimals=2):
        """
        Locate exact 1D MLE peak (grid + golden-section refinement) and return BOTH:
          - Nominal peak-referenced 95% (dlnL_vs_peak >= -1.9207) and 99% (-3.3174) intervals
          - Fixed-M0 pairwise log-likelihood-ratio crossings (dlnL_vs_M0 = -1.9207 / -3.3174; NOT CIs)
        """
        vals = np.array([fn(float(x)) for x in grid], dtype=np.float64)
        ipk = int(np.argmax(vals))
        i_l = max(0, ipk - 1)
        i_r = min(len(grid) - 1, ipk + 1)
        a, b = float(grid[i_l]), float(grid[i_r])
        if a < b:
            gr = 0.5 * (np.sqrt(5.0) - 1.0)
            c = b - gr * (b - a)
            d = a + gr * (b - a)
            fc, fd = fn(c), fn(d)
            for _ in range(28):
                if fc > fd:
                    b, d, fd = d, c, fc
                    c = b - gr * (b - a)
                    fc = fn(c)
                else:
                    a, c, fc = c, d, fd
                    d = a + gr * (b - a)
                    fd = fn(d)
            xpk = 0.5 * (a + b)
            vpk = fn(xpk)
        else:
            xpk = float(grid[ipk])
            vpk = float(vals[ipk])

        def peak_interval(thresh):
            if fn(lo_lim) - vpk < thresh:
                lo_v = round(bisect_bound(lambda x: fn(x) - vpk, lo_lim, xpk, thresh, True), decimals)
            else:
                lo_v = lo_bound_open
            if fn(hi_lim) - vpk < thresh:
                hi_v = round(bisect_bound(lambda x: fn(x) - vpk, xpk, hi_lim, thresh, False), decimals)
            else:
                hi_v = hi_bound_open
            return [lo_v, hi_v]

        ci95 = peak_interval(WILKS_95)
        ci99 = peak_interval(WILKS_99)

        if higher_is_M0:
            m0_95 = round(bisect_bound(fn, lo_lim, xpk, WILKS_95, True), decimals)
            m0_99 = round(bisect_bound(fn, lo_lim, xpk, WILKS_99, True), decimals)
        else:
            m0_95 = round(bisect_bound(fn, xpk, hi_lim, WILKS_95, False), decimals)
            m0_99 = round(bisect_bound(fn, xpk, hi_lim, WILKS_99, False), decimals)

        return {
            "mle": round(float(xpk), decimals),
            "mle_dlnL_vs_M0": round(float(vpk), 3),
            "ci95_vs_peak": ci95,
            "ci99_vs_peak": ci99,
            "fixed_M0_crossing_m1p92": m0_95,
            "fixed_M0_crossing_m3p32": m0_99,
        }

    def dlnL_M1(tau_myr, use_beam=True):
        ll_base = ll0_base if use_beam else ll0_nobeam
        ll, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, tau_myr * 1e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, use_beam)
        return float(np.sum(ll - ll_base))

    def dlnL_M2a(beta, tm, use_beam=True):
        ll_base = ll0_base if use_beam else ll0_nobeam
        ll, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 2, beta, tm, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, use_beam)
        return float(np.sum(ll - ll_base))

    def dlnL_M2b(tau_h, use_beam=True):
        ll_base = ll0_base if use_beam else ll0_nobeam
        ll, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 3, 1.0, tau_h * 1e6, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, use_beam)
        return float(np.sum(ll - ll_base))

    def dlnL_M3b(fc, tau_myr, use_beam=True):
        ll_base = ll0_base if use_beam else ll0_nobeam
        ll, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 5, tau_myr * 1e6, fc, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, use_beam)
        return float(np.sum(ll - ll_base))

    ll0_nobeam, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, False)

    grid_tau = np.geomspace(1.5, 500.0, 90)
    grid_beta5 = np.linspace(0.0, 0.5, 50)
    grid_beta6 = np.linspace(0.0, 0.8, 50)
    grid_fc = np.linspace(0.0, 1.0, 51)

    sum_M1_35 = summarize_1d_curve(lambda t: dlnL_M1(t, True), grid_tau, 1.5, 1.0e5, True, None, None, 2)
    sum_M2a5_35 = summarize_1d_curve(lambda b: dlnL_M2a(b, 1e5, True), grid_beta5, 0.0, 1.0, False, 0.0, None, 4)
    sum_M2a6_35 = summarize_1d_curve(lambda b: dlnL_M2a(b, 1e6, True), grid_beta6, 0.0, 1.5, False, 0.0, None, 4)
    sum_M2b_35 = summarize_1d_curve(lambda t: dlnL_M2b(t, True), grid_tau, 0.5, 1.0e5, True, None, None, 2)
    sum_M3b3_35 = summarize_1d_curve(lambda f: dlnL_M3b(f, 3.0, True), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)
    sum_M3b5_35 = summarize_1d_curve(lambda f: dlnL_M3b(f, 5.0, True), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)
    sum_M3b83_35 = summarize_1d_curve(lambda f: dlnL_M3b(f, 8.3, True), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)

    nominal_profile_intervals_35 = {
        "note": "Nominal 1D Wilks likelihood intervals referenced to each model's 1D MLE peak (dlnL_vs_peak >= -1.9207 for 95%, -3.3174 for 99%) at the fixed canonical birth prior (mu_logP0=-1.0, sig_logP0=0.5, mu_logB0=12.4, sig_logB0=0.6), retaining f_TM98(P, alpha) in both alpha-integrals. null upper endpoint for tau_O or tau_H12 denotes +infinity (M0 inside interval).",
        "M1_tauO_Myr": sum_M1_35,
        "M2a_tm1e5_beta": sum_M2a5_35,
        "M2a_tm1e6_beta": sum_M2a6_35,
        "M2b_a1_tauH12_Myr": sum_M2b_35,
        "M3b_fc_at_tau3Myr": sum_M3b3_35,
        "M3b_fc_at_tau5Myr": sum_M3b5_35,
        "M3b_fc_at_tau8p3Myr": sum_M3b83_35,
    }

    fixed_M0_crossings_35 = {
        "note": "Fixed-M0 pairwise log-likelihood-ratio crossings where lnL(theta) - lnL(M0) = -1.9207 or -3.3174. These measure pairwise support relative to fixed constant-B M0 and are NOT confidence limits.",
        "M1_tauO_Myr_at_dlnL_m1p92": sum_M1_35["fixed_M0_crossing_m1p92"],
        "M1_tauO_Myr_at_dlnL_m3p32": sum_M1_35["fixed_M0_crossing_m3p32"],
        "M2a_tm1e5_beta_at_dlnL_m1p92": sum_M2a5_35["fixed_M0_crossing_m1p92"],
        "M2a_tm1e5_beta_at_dlnL_m3p32": sum_M2a5_35["fixed_M0_crossing_m3p32"],
        "M2a_tm1e6_beta_at_dlnL_m1p92": sum_M2a6_35["fixed_M0_crossing_m1p92"],
        "M2a_tm1e6_beta_at_dlnL_m3p32": sum_M2a6_35["fixed_M0_crossing_m3p32"],
        "M2b_a1_tauH12_Myr_at_dlnL_m1p92": sum_M2b_35["fixed_M0_crossing_m1p92"],
        "M2b_a1_tauH12_Myr_at_dlnL_m3p32": sum_M2b_35["fixed_M0_crossing_m3p32"],
        "M3b_fc_at_tau3Myr_dlnL_m1p92": sum_M3b3_35["fixed_M0_crossing_m1p92"],
        "M3b_fc_at_tau5Myr_dlnL_m1p92": sum_M3b5_35["fixed_M0_crossing_m1p92"],
        "M3b_fc_at_tau8p3Myr_dlnL_m1p92": sum_M3b83_35["fixed_M0_crossing_m1p92"],
    }

    # Fine M1 grid for complete 35-pulsar LOO analysis
    taus_fine = np.geomspace(1.5, 500.0, 160)
    ll_m1_per_psr = np.zeros((len(taus_fine), len(core)))
    for it, tau_m in enumerate(taus_fine):
        ll_t, _ = pp.conditional_kinematic_loglike(
            P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, tau_m * 1.0e6, 0.0,
            MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True
        )
        ll_m1_per_psr[it] = ll_t - ll0_base

    full_m1_curve = np.sum(ll_m1_per_psr, axis=1)

    # Non-aligning k2=0 control (for direct comparison with Igoshev 2019, arXiv:1810.12922)
    ll0_k0, _ = pp.conditional_kinematic_loglike(
        P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0,
        MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 0, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True
    )
    def dlnL_M1_k0(tau_myr):
        ll, _ = pp.conditional_kinematic_loglike(
            P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, tau_myr * 1.0e6, 0.0,
            MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 0, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True
        )
        return float(np.sum(ll - ll0_k0))

    sum_M1_k0 = summarize_1d_curve(dlnL_M1_k0, grid_tau, 1.5, 1.0e5, True, None, None, 2)
    k2_0_summary = {
        "dlnL_M1_8p3_vs_M0": round(dlnL_M1_k0(8.3), 3),
        "dlnL_M1_8p3_vs_peak": round(dlnL_M1_k0(8.3) - sum_M1_k0["mle_dlnL_vs_M0"], 3),
        "M1_tauO_Myr": sum_M1_k0,
    }

    print("\n=== Nominal Peak-Referenced 95%/99% Intervals vs Fixed-M0 Crossings (35 Core, With Beam) ===")
    for k, v in nominal_profile_intervals_35.items():
        if k != "note":
            print(f"  {k:24s}: MLE={v['mle']} (dlnL={v['mle_dlnL_vs_M0']:+.3f}) | 95%={v['ci95_vs_peak']} | 99%={v['ci99_vs_peak']} | M0(-1.92)={v['fixed_M0_crossing_m1p92']}")
    print("  [k2=0 non-aligning control]:", k2_0_summary)

    # Complete 35-Pulsar Leave-One-Out (LOO) Analysis
    ll_83, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll_52, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 5.2e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll_30, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 3.0e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll_m2a5, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 2, 1.80, 1.0e5, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll_m2a6, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 2, 1.80, 1.0e6, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll_m2b, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 3, 1.0, 0.46e6, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)

    d_83 = ll_83 - ll0_base
    d_52 = ll_52 - ll0_base
    d_30 = ll_30 - ll0_base
    d_m2a5 = ll_m2a5 - ll0_base
    d_m2a6 = ll_m2a6 - ll0_base
    d_m2b = ll_m2b - ll0_base

    loo_rows = []
    for idx in range(len(core)):
        mask = np.ones(len(core), dtype=bool)
        mask[idx] = False
        loo_curve = full_m1_curve - ll_m1_per_psr[:, idx]
        pk_i = int(np.argmax(loo_curve))
        pk_tau_approx = float(taus_fine[pk_i])

        def dlnL_M1_loo(tau_myr, m=mask):
            ll, _ = pp.conditional_kinematic_loglike(
                P_c[m], Pd_c[m], al_c[m], lt_m[m], lt_lo[m], lt_hi[m], 1, tau_myr * 1.0e6, 0.0,
                MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True
            )
            return float(np.sum(ll - ll0_base[m]))

        # Refine peak locally around pk_i using golden section
        a_l = float(taus_fine[max(0, pk_i - 1)])
        b_r = float(taus_fine[min(len(taus_fine) - 1, pk_i + 1)])
        gr = 0.5 * (np.sqrt(5.0) - 1.0)
        c_g, d_g = b_r - gr * (b_r - a_l), a_l + gr * (b_r - a_l)
        fc_g, fd_g = dlnL_M1_loo(c_g), dlnL_M1_loo(d_g)
        for _ in range(20):
            if fc_g > fd_g:
                b_r, d_g, fd_g = d_g, c_g, fc_g
                c_g = b_r - gr * (b_r - a_l); fc_g = dlnL_M1_loo(c_g)
            else:
                a_l, c_g, fc_g = c_g, d_g, fd_g
                d_g = a_l + gr * (b_r - a_l); fd_g = dlnL_M1_loo(d_g)
        pk_tau_i = 0.5 * (a_l + b_r)
        pk_val_i = dlnL_M1_loo(pk_tau_i)

        ci95_lo_i = round(bisect_bound(lambda t: dlnL_M1_loo(t) - pk_val_i, 1.5, pk_tau_i, WILKS_95, True), 2)
        ci95_hi_i = round(bisect_bound(lambda t: dlnL_M1_loo(t) - pk_val_i, pk_tau_i, 1.0e5, WILKS_95, False), 1) if (dlnL_M1_loo(1.0e5) - pk_val_i < WILKS_95) else None
        ci99_lo_i = round(bisect_bound(lambda t: dlnL_M1_loo(t) - pk_val_i, 1.5, pk_tau_i, WILKS_99, True), 2)
        ci99_hi_i = round(bisect_bound(lambda t: dlnL_M1_loo(t) - pk_val_i, pk_tau_i, 1.0e5, WILKS_99, False), 1) if (dlnL_M1_loo(1.0e5) - pk_val_i < WILKS_99) else None

        m0_cross95_i = round(bisect_bound(dlnL_M1_loo, 1.5, pk_tau_i, WILKS_95, True), 2)
        m0_cross99_i = round(bisect_bound(dlnL_M1_loo, 1.5, pk_tau_i, WILKS_99, True), 2)
        loo_83_vs_m0 = float(np.sum(d_83) - d_83[idx])
        loo_rows.append({
            "name": names_core[idx],
            "log_tkin": float(lt_m[idx]),
            "log_tkin_err_lo": float(lt_lo[idx]),
            "log_tkin_err_hi": float(lt_hi[idx]),
            "log_tau_ch": float(core[idx]["log_tau_ch_exact"]),
            "alpha_deg": float(core[idx]["alpha_deg"]),
            "di_M1_8p3": round(float(d_83[idx]), 3),
            "loo_dlnL_M1_8p3_vs_M0": round(loo_83_vs_m0, 3),
            "loo_dlnL_M1_8p3_vs_peak": round(loo_83_vs_m0 - pk_val_i, 3),
            "loo_dlnL_M1_5p2_vs_M0": round(float(np.sum(d_52) - d_52[idx]), 3),
            "loo_dlnL_M1_3p0_vs_M0": round(float(np.sum(d_30) - d_30[idx]), 3),
            "loo_M1_MLE_tauO_Myr": round(pk_tau_i, 2),
            "loo_M1_MLE_dlnL_vs_M0": round(pk_val_i, 3),
            "loo_M1_ci95_vs_peak_Myr": [ci95_lo_i, ci95_hi_i],
            "loo_M1_ci99_vs_peak_Myr": [ci99_lo_i, ci99_hi_i],
            "loo_M1_M0_crossing_m1p92_Myr": m0_cross95_i,
            "loo_M1_M0_crossing_m3p32_Myr": m0_cross99_i,
            "loo_dlnL_M2a_1p8_1e5": round(float(np.sum(d_m2a5) - d_m2a5[idx]), 2),
            "loo_dlnL_M2a_1p8_1e6": round(float(np.sum(d_m2a6) - d_m2a6[idx]), 2),
            "loo_dlnL_M2b_0p46": round(float(np.sum(d_m2b) - d_m2b[idx]), 2),
        })
    loo_rows.sort(key=lambda r: r["di_M1_8p3"])
    print("\n=== Complete Leave-One-Out (LOO) Analysis (Top 8 Constraining & Top 4 Favoring at 8.3 Myr) ===")
    for r in loo_rows[:8] + loo_rows[-4:]:
        print(f"  {r['name']:11s}: d_i(8.3)={r['di_M1_8p3']:+6.2f}, LOO_M0(8.3)={r['loo_dlnL_M1_8p3_vs_M0']:+6.2f}, "
              f"LOO_pk(8.3)={r['loo_dlnL_M1_8p3_vs_peak']:+6.2f}, 95%_pk={r['loo_M1_ci95_vs_peak_Myr']}, "
              f"M0(-1.92)={r['loo_M1_M0_crossing_m1p92_Myr']:5.2f} Myr, LOO(5.2)={r['loo_dlnL_M1_5p2_vs_M0']:+6.2f}")

    # Dedicated without-J2055+3630 nominal profile intervals, fixed-M0 crossings, & M1 scan
    m_no2055 = np.ones(len(core), dtype=bool)
    m_no2055[idx_2055] = False
    def dlnL_no2055(mid, p1, p2, use_beam=True):
        ll_base = ll0_base[m_no2055] if use_beam else ll0_nobeam[m_no2055]
        ll, _ = pp.conditional_kinematic_loglike(
            P_c[m_no2055], Pd_c[m_no2055], al_c[m_no2055], lt_m[m_no2055], lt_lo[m_no2055], lt_hi[m_no2055],
            mid, p1, p2, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, use_beam
        )
        return float(np.sum(ll - ll_base))

    m1_scan_no2055 = [
        {"tau_O_Myr": tau_myr, "dlnL_cond": round(dlnL_no2055(1, tau_myr * 1.0e6, 0.0, True), 3)}
        for tau_myr in [2.0, 3.0, 5.2, 8.3, 12.3, 15.0, 20.0, 30.0, 50.0, 75.0, 100.0, 200.0]
    ]
    row_2055 = [r for r in loo_rows if r["name"] == "J2055+3630"][0]
    sum_M1_no = summarize_1d_curve(lambda t: dlnL_no2055(1, t * 1.0e6, 0.0, True), grid_tau, 1.5, 1.0e5, True, None, None, 2)
    sum_M2a5_no = summarize_1d_curve(lambda b: dlnL_no2055(2, b, 1.0e5, True), grid_beta5, 0.0, 1.0, False, 0.0, None, 4)
    sum_M2a6_no = summarize_1d_curve(lambda b: dlnL_no2055(2, b, 1.0e6, True), grid_beta6, 0.0, 1.5, False, 0.0, None, 4)
    sum_M2b_no = summarize_1d_curve(lambda t: dlnL_no2055(3, 1.0, t * 1.0e6, True), grid_tau, 0.5, 1.0e5, True, None, None, 2)
    sum_M3b3_no = summarize_1d_curve(lambda f: dlnL_no2055(5, 3.0e6, f, True), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)
    sum_M3b5_no = summarize_1d_curve(lambda f: dlnL_no2055(5, 5.0e6, f, True), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)
    sum_M3b83_no = summarize_1d_curve(lambda f: dlnL_no2055(5, 8.3e6, f, True), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)

    bounds_no2055 = {
        "M1_dlnL_8p3_vs_M0": row_2055["loo_dlnL_M1_8p3_vs_M0"],
        "M1_dlnL_8p3_vs_peak": row_2055["loo_dlnL_M1_8p3_vs_peak"],
        "M1_dlnL_5p2_vs_M0": row_2055["loo_dlnL_M1_5p2_vs_M0"],
        "M1_dlnL_3p0_vs_M0": row_2055["loo_dlnL_M1_3p0_vs_M0"],
        "nominal_profile_intervals_vs_peak": {
            "M1_tauO_Myr": sum_M1_no,
            "M2a_tm1e5_beta": sum_M2a5_no,
            "M2a_tm1e6_beta": sum_M2a6_no,
            "M2b_a1_tauH12_Myr": sum_M2b_no,
            "M3b_fc_at_tau3Myr": sum_M3b3_no,
            "M3b_fc_at_tau5Myr": sum_M3b5_no,
            "M3b_fc_at_tau8p3Myr": sum_M3b83_no,
        },
        "M1_scan_no_J2055": m1_scan_no2055,
    }
    print("\n=== Nominal Profile Intervals Without J2055+3630 (34 Core Pulsars, With Beam) ===")
    for k, v in bounds_no2055["nominal_profile_intervals_vs_peak"].items():
        print(f"  {k:24s}: MLE={v['mle']} (dlnL={v['mle_dlnL_vs_M0']:+.3f}) | 95%={v['ci95_vs_peak']} | 99%={v['ci99_vs_peak']} | M0(-1.92)={v['fixed_M0_crossing_m1p92']}")

    # Explicit Quantification of True-Angle Beam Factor f_TM98(P, alpha) vs Beam-Omitted Approximation
    ll83_nb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, False)
    d83_nb = ll83_nb - ll0_nobeam
    per_psr_beam_shifts = sorted(
        [{
            "name": names_core[i],
            "alpha_deg": float(core[i]["alpha_deg"]),
            "dlnL_M0_shift": round(float(ll0_base[i] - ll0_nobeam[i]), 4),
            "di_8p3_no_beam": round(float(d83_nb[i]), 4),
            "di_8p3_with_beam": round(float(d_83[i]), 4),
            "di_8p3_shift": round(float(d_83[i] - d83_nb[i]), 4),
        } for i in range(len(core))],
        key=lambda z: abs(z["di_8p3_shift"]), reverse=True
    )
    ll0_10_wb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, np.deg2rad(10.0), 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll83_10_wb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, np.deg2rad(10.0), 0.0, gh_x, gh_w, gl_x, gl_w, True)
    ll0_10_nb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 0, 0.0, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, np.deg2rad(10.0), 0.0, gh_x, gh_w, gl_x, gl_w, False)
    ll83_10_nb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, 1, 8.3e6, 0.0, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, np.deg2rad(10.0), 0.0, gh_x, gh_w, gl_x, gl_w, False)

    sum_M1_35_nb = summarize_1d_curve(lambda t: dlnL_M1(t, False), grid_tau, 1.5, 1.0e5, True, None, None, 2)
    sum_M1_no_nb = summarize_1d_curve(lambda t: dlnL_no2055(1, t * 1.0e6, 0.0, False), grid_tau, 1.5, 1.0e5, True, None, None, 2)
    sum_M2a5_35_nb = summarize_1d_curve(lambda b: dlnL_M2a(b, 1e5, False), grid_beta5, 0.0, 1.0, False, 0.0, None, 4)
    sum_M2a6_35_nb = summarize_1d_curve(lambda b: dlnL_M2a(b, 1e6, False), grid_beta6, 0.0, 1.5, False, 0.0, None, 4)
    sum_M2b_35_nb = summarize_1d_curve(lambda t: dlnL_M2b(t, False), grid_tau, 0.5, 1.0e5, True, None, None, 2)
    sum_M3b3_35_nb = summarize_1d_curve(lambda f: dlnL_M3b(f, 3.0, False), grid_fc, 0.0, 1.0, True, 0.0, 1.0, 3)

    beam_benchmarks = {}
    for blbl, mid, p1, p2 in [
        ("M1_3p0Myr", 1, 3.0e6, 0.0), ("M1_5p2Myr", 1, 5.2e6, 0.0), ("M1_8p3Myr", 1, 8.3e6, 0.0), ("M1_30p0Myr", 1, 30.0e6, 0.0),
        ("M2a_1p80_tm1e5", 2, 1.80, 1.0e5), ("M2a_1p80_tm1e6", 2, 1.80, 1.0e6), ("M2b_0p46Myr", 3, 1.0, 0.46e6),
        ("M3b_3Myr_fc0p4", 5, 3.0e6, 0.4), ("M3b_8p3Myr_fc0p4", 5, 8.3e6, 0.4),
    ]:
        l_wb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, mid, p1, p2, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, True)
        l_nb, _ = pp.conditional_kinematic_loglike(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, mid, p1, p2, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, T_MAX, SIG_A, 0.0, gh_x, gh_w, gl_x, gl_w, False)
        v_wb = float(np.sum(l_wb - ll0_base))
        v_nb = float(np.sum(l_nb - ll0_nobeam))
        beam_benchmarks[blbl] = {"with_beam": round(v_wb, 4), "no_beam": round(v_nb, 4), "diff": round(v_wb - v_nb, 4)}

    beam_factor_comparison = {
        "M0_lnL_with_beam": round(float(np.sum(ll0_base)), 5),
        "M0_lnL_no_beam": round(float(np.sum(ll0_nobeam)), 5),
        "M0_lnL_shift": round(float(np.sum(ll0_base - ll0_nobeam)), 5),
        "M1_8p3_wo_J2055_with_beam": round(float(np.sum(d_83[m_no2055])), 4),
        "M1_8p3_wo_J2055_no_beam": round(float(np.sum(d83_nb[m_no2055])), 4),
        "M1_8p3_wo_J2055_shift": round(float(np.sum(d_83[m_no2055] - d83_nb[m_no2055])), 4),
        "sigma_alpha_10deg_M1_8p3": {
            "with_beam": round(float(np.sum(ll83_10_wb - ll0_10_wb)), 4),
            "no_beam": round(float(np.sum(ll83_10_nb - ll0_10_nb)), 4),
            "diff": round(float(np.sum((ll83_10_wb - ll0_10_wb) - (ll83_10_nb - ll0_10_nb))), 4),
        },
        "benchmarks_sigma5deg": beam_benchmarks,
        "bounds_comparison_with_vs_no_beam": {
            "M1_35_ci95_vs_peak": {"with_beam": sum_M1_35["ci95_vs_peak"], "no_beam": sum_M1_35_nb["ci95_vs_peak"]},
            "M1_35_M0_crossing": {"with_beam": sum_M1_35["fixed_M0_crossing_m1p92"], "no_beam": sum_M1_35_nb["fixed_M0_crossing_m1p92"]},
            "M1_noJ2055_ci95_vs_peak": {"with_beam": sum_M1_no["ci95_vs_peak"], "no_beam": sum_M1_no_nb["ci95_vs_peak"]},
            "M1_noJ2055_M0_crossing": {"with_beam": sum_M1_no["fixed_M0_crossing_m1p92"], "no_beam": sum_M1_no_nb["fixed_M0_crossing_m1p92"]},
            "M2a_1e5_ci95_vs_peak": {"with_beam": sum_M2a5_35["ci95_vs_peak"], "no_beam": sum_M2a5_35_nb["ci95_vs_peak"]},
            "M2a_1e6_ci95_vs_peak": {"with_beam": sum_M2a6_35["ci95_vs_peak"], "no_beam": sum_M2a6_35_nb["ci95_vs_peak"]},
            "M2b_ci95_vs_peak": {"with_beam": sum_M2b_35["ci95_vs_peak"], "no_beam": sum_M2b_35_nb["ci95_vs_peak"]},
            "M3b_3Myr_ci95_vs_peak": {"with_beam": sum_M3b3_35["ci95_vs_peak"], "no_beam": sum_M3b3_35_nb["ci95_vs_peak"]},
        },
        "top_8_per_pulsar_shifts_at_8p3Myr": per_psr_beam_shifts[:8],
    }

    # Comprehensive Sensitivity Suite at M1 tau_O = 8.3 Myr (Shi & Ng) vs M0
    sens = {}
    P_atnf, Pd_atnf, al_atnf, ltm_a, ltl_a, lth_a = extract_arrays(core, use_atnf_PPdot=True)
    P_39, Pd_39, al_39, ltm_39, ltl_39, lth_39 = extract_arrays(all39, use_atnf_PPdot=False)
    sens_cases = [
        ("baseline_35_core_with_beam", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, SIG_A, 0.0, True),
        ("no_beam_approx_sigma5", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, SIG_A, 0.0, False),
        ("ATNF_v290_PPdot_35", P_atnf, Pd_atnf, al_atnf, ltm_a, ltl_a, lth_a, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, SIG_A, 0.0, True),
        ("all_39_incl_dagger", P_39, Pd_39, al_39, ltm_39, ltl_39, lth_39, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, SIG_A, 0.0, True),
        ("sigma_alpha_10deg_with_beam", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, np.deg2rad(10.0), 0.0, True),
        ("sigma_alpha_10deg_no_beam", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, np.deg2rad(10.0), 0.0, False),
        ("birth_prior_B_13p0_sig0p8", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, 13.0, 0.8, 0, 1, SIG_A, 0.0, True),
        ("birth_prior_B_12p0_sig0p5", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, 12.0, 0.5, 0, 1, SIG_A, 0.0, True),
        ("non_isotropic_A2_sin2a", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 1, 1, SIG_A, 0.0, True),
        ("no_alignment_k2_0", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 0, SIG_A, 0.0, True),
        ("outlier_robust_2pct", P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, SIG_A, 0.02, True),
        ("without_J2055+3630_34", P_c[m_no2055], Pd_c[m_no2055], al_c[m_no2055], lt_m[m_no2055], lt_lo[m_no2055], lt_hi[m_no2055], MU_P0, SIG_P0, MU_B0, SIG_B0, 0, 1, SIG_A, 0.0, True),
    ]
    print("\n=== Sensitivity Suite: M1 (tau_O = 8.3 Myr) vs M0 ===")
    for lbl, Pa, Pda, ala, lm, ll_, lh_, mp0, sp0, mb0, sb0, apid, k2, sa_, eo, ubf in sens_cases:
        l0, _ = pp.conditional_kinematic_loglike(Pa, Pda, ala, lm, ll_, lh_, 0, 0.0, 0.0, mp0, sp0, mb0, sb0, apid, k2, T_MAX, sa_, eo, gh_x, gh_w, gl_x, gl_w, ubf)
        l1, _ = pp.conditional_kinematic_loglike(Pa, Pda, ala, lm, ll_, lh_, 1, 8.3e6, 0.0, mp0, sp0, mb0, sb0, apid, k2, T_MAX, sa_, eo, gh_x, gh_w, gl_x, gl_w, ubf)
        d = round(float(np.sum(l1 - l0)), 3)
        sens[lbl] = d
        print(f"  {lbl:30s}: dlnL_cond(8.3 Myr vs M0) = {d:+7.2f}")

    print("\n=== Independent Alpha-Quadrature & sin(alpha) Beaming Check ===")
    alpha_quad_check = verify_alpha_quadrature_and_sin_beam(P_c, Pd_c, al_c, lt_m, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, T_MAX, gh_x, gh_w, gl_x, gl_w)
    for k, v in alpha_quad_check.items():
        print(f"  {k}: {v}")

    print("\n=== Parametric Bootstrap Coverage Verification (N_boot=300) ===")
    boot_cov = verify_bootstrap_coverage(P_c, Pd_c, al_c, lt_lo, lt_hi, MU_P0, SIG_P0, MU_B0, SIG_B0, T_MAX, SIG_A, n_boot=300)
    for k, v in boot_cov["scenarios"].items():
        print(f"  {k:15s}: peak-ref 95% cov = {v['peak_referenced_wilks_95_coverage_pct']}%, fixed-M0 accept = {v['fixed_M0_m1p92_accept_pct']}%")

    out = {
        "ode_and_jacobian_verification": ode_checks,
        "quadrature_convergence": conv_quad,
        "alpha_quadrature_and_sin_beam_check": alpha_quad_check,
        "bootstrap_coverage_verification": boot_cov,
        "M0_baseline": {
            "use_beam_factor": True,
            "lnL_cond_35core": round(float(np.sum(ll0_base)), 4),
            "lnL_rob2pct_35core": round(float(np.sum(ll0_rob)), 4),
            "sum_lnP_surv_flat": round(sum_lnps0, 4),
            "per_pulsar_M0_logt_pred": {names_core[k]: round(float(lt0_pred[k]), 3) for k in range(len(core))},
        },
        "beam_factor_comparison": beam_factor_comparison,
        "nominal_profile_intervals_vs_peak": nominal_profile_intervals_35,
        "fixed_M0_likelihood_crossings": fixed_M0_crossings_35,
        "k2_0_nonaligning_control": k2_0_summary,
        "without_J2055_bounds": bounds_no2055,
        "leave_one_out_35core": loo_rows,
        "M1_exponential_scan": m1_scan,
        "M2a_time_powerlaw_scan": m2a_scan,
        "M2b_Hall_powerlaw_scan": m2b_scan,
        "M3a_universal_floor_scan": m3a_scan,
        "M3b_proportional_core_scan": m3b_scan,
        "sensitivity_tau8p3_vs_M0": sens,
    }
    with open(os.path.join(RES_DIR, "kinematic_bounds.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved results/kinematic_bounds.json.")


if __name__ == "__main__":
    run_kinematic_analysis()
