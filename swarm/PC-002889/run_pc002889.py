#!/usr/bin/env python3
"""
Module 5: Unified Multi-Constraint Analysis & Inference Driver for PC-002889
("Do early Milky Way r-process abundances require an additional prompt source?").

Revised after Review Round 1 to address all three review requests:
  1. Explicit 95% CL pass criterion (3-term halo chi^2_halo,3 <= 7.815, 3 dof),
     dense evaluated t_i grid (no ungridded interpolation), 3-seed averaging at
     N_halo = 1600, and full parameter-space range across M_mix in [2e7, 7e7] Msun,
     eta_BNS in [1e-3, 1e-2], tau_SF_ref in [4, 16] Gyr, and sigma_kick in [0, 80] km/s.
     Also corrects an 8-Myr acausal timing offset in the original discrete simulator
     (where BNS mergers were scheduled at t_birth + tau_d while CCSN Fe arrived at
     t_birth + 8 Myr, allowing tau_d < 8 Myr mergers to precede their progenitor CCSNe)
     by enforcing causal post-DNS-formation timing t_dep,BNS = t_birth + 8 Myr + tau_gw,
     while auditing the original uncorrected timing (bns_offset=0) side by side.
  2. Exact prior distributions (20,000 draws through the same forward model) reported
     side by side with posteriors for BOTH f_prompt(z=0) and derived f_prompt([Fe/H]<-2.5)
     across the production 320k MCMC and every sensitivity run, plus an explicit
     prior-sensitivity run placing a flat Uniform(0,1) prior directly on f_prompt([Fe/H]<-2.5).
  3. Replaces the legacy single-epoch constant-SFR halo likelihood with a Numba-accelerated
     exact proto-halo/metallicity mixture compound-Poisson likelihood (8 M_gal x 8 [Fe/H]
     cells, exact outflow-consistent ramp SFR, exact Poisson k=0..3 + conditional
     Fenton-Wilkinson k>=4 + CCSN Fe scatter), cross-validated directly against the
     discrete multi-halo simulator at matched parameters (agreeing to ~0.01-0.04 dex in
     median [Eu/Fe], <=0.015 in f_0, and ~0.01-0.05 dex in IQR) and compared explicitly
     against the legacy single-epoch likelihood and uncorrected timing on f_prompt.

Writes results_summary.json next to this script (~8-10 min on <=2 CPU cores; pass
--mcmc-only to rerun Step 6 using existing Steps 1-5 in results_summary.json).
"""
import json
import math
import os
import sys
import time
import numpy as np
from numba import njit
from scipy.special import erf, erfinv, exp1

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)

from analytic_theory import (
    run_analytic_verification,
    _pl_norm,
    protohalo_properties,
    T_MAX_MYR,
)
from pulsar_and_disk import (
    load_pc002889_data,
    dns_pulsar_loglike,
    run_pulsar_and_disk_benchmarks,
    eval_disk_chi2,
    disk_sfh,
)
from stochastic_halo_gce import (
    run_halo_model,
    run_stochastic_convergence_and_limits,
)

PASS_CHI2_3_95 = 7.815  # 95% CL threshold for chi^2 with 3 dof (med, IQR, f_0)
RESULTS_PATH = os.path.join(BASE_DIR, "results_summary.json")


# ---------------------------------------------------------------------------
# Halo Likelihood Evaluator (Brauer+2021 RPA + Holmbeck+2020 RPA DR4)
# ---------------------------------------------------------------------------
def eval_halo_chi2(sim_25, dataset="RPA_full", sigma_nuc_dex=0.0):
    """
    Evaluate goodness-of-fit chi^2 of simulated [Fe/H] < -2.5 halo stars against
    observational survival statistics:
      - RPA_full (Brauer+2021 Table 1: 83 det + 11 ul, <[Fe/H]> = -2.7):
          <[Eu/Fe]> = +0.30 +- 0.10, IQR_Eu = 0.50 (+0.15/-0.10), f_0 = 0.04 (+0.10/-0.04, UL)
          plus Holmbeck+2020 RPA DR4 r-I = 36.7 +- 6.5%, r-II(>0.7) = 6.7 +- 3.4%
      - R14 (Brauer+2021 Table 1: 36 det + 4 ul, <[Fe/H]> = -2.9):
          <[Eu/Fe]> = +0.20 +- 0.20, IQR_Eu = 0.38 (+0.51/-0.14), f_0 = 0.04 (+0.11/-0.04)
      - RPA_DR4 (Holmbeck+2020 direct: 41 det + 14 ul):
          med = +0.32 +- 0.10, IQR = 0.44 +- 0.12, f_0 <= 0.10, r-I = 36.7 +- 6.5%, r-II = 6.7 +- 3.4%.
    """
    if not sim_25.get("valid", False):
        return {"chi2_halo": 1e6, "chi2_halo_core3": 1e6, "chi2_med": 1e6, "chi2_iqr": 1e6, "chi2_f0": 1e6, "chi2_r12": 0.0}

    if dataset == "RPA_full":
        obs_med, err_med = 0.30, np.hypot(0.10, sigma_nuc_dex)
        obs_iqr, err_iqr_hi, err_iqr_lo = 0.50, 0.15, 0.10
        obs_f0, err_f0_hi = 0.04, 0.10
    elif dataset == "R14":
        obs_med, err_med = 0.20, np.hypot(0.20, sigma_nuc_dex)
        obs_iqr, err_iqr_hi, err_iqr_lo = 0.38, 0.51, 0.14
        obs_f0, err_f0_hi = 0.04, 0.11
    elif dataset == "RPA_DR4":
        obs_med, err_med = 0.32, np.hypot(0.10, sigma_nuc_dex)
        obs_iqr, err_iqr_hi, err_iqr_lo = 0.44, 0.12, 0.12
        obs_f0, err_f0_hi = 0.04, 0.10
    else:
        raise ValueError(dataset)

    med_mod = max(sim_25["median_EuFe_all"], -2.5)
    iqr_mod = sim_25["IQR_Eu_all"] if np.isfinite(sim_25["IQR_Eu_all"]) else 3.0
    f0_mod = sim_25["f0_exact"]

    chi2_med = ((med_mod - obs_med) / err_med) ** 2
    err_iqr = err_iqr_hi if iqr_mod >= obs_iqr else err_iqr_lo
    chi2_iqr = ((iqr_mod - obs_iqr) / err_iqr) ** 2
    chi2_f0 = (((f0_mod - obs_f0) / err_f0_hi) ** 2) if f0_mod > obs_f0 else 0.0
    chi2_r12 = (((sim_25["f_rI"] - 0.367) / 0.065) ** 2 + ((sim_25["f_rII_0p7"] - 0.067) / 0.034) ** 2)

    return {
        "chi2_halo": float(chi2_med + chi2_iqr + chi2_f0 + chi2_r12),
        "chi2_halo_core3": float(chi2_med + chi2_iqr + chi2_f0),
        "chi2_med": float(chi2_med),
        "chi2_iqr": float(chi2_iqr),
        "chi2_f0": float(chi2_f0),
        "chi2_r12": float(chi2_r12),
    }


# ---------------------------------------------------------------------------
# Numba-Compiled Exact Proto-Halo / Metallicity Mixture Semi-Analytic Halo Engine
# ---------------------------------------------------------------------------
@njit(cache=True)
def _eval_mixture_halo_numba(
    t_i, mtype_id, a1, a2_or_tc, A, n1_norm, n2_norm,
    f_p0, lam_0, sig_y, sigma_kick_kms, bns_offset_Myr, f_Fe_CC_z0, dt,
    w_arr, ncc_scale_arr, var_ln_fe_arr, F_pr_arr, v_esc_arr, r_g_arr,
    t_rep_arr, s_rep_arr, K_mat, gl_x, gl_w,
):
    """
    Exact deterministic reduction of the discrete multi-halo simulator across
    n_m x n_t proto-halo & metallicity cells in [Fe/H] in [-4.0, -2.5]:
      - Outflow-consistent ramp SFR causal delay kernel K_mat[c, s_birth]
      - Exact Poisson k=0, 1, 2, 3 terms + conditional Fenton-Wilkinson for k>=4
      - CCSN Fe yield/Poisson scatter + 0.15 dex observational error.
    mtype_id: 0 = single_pl, 1 = mn24_2pl, 2 = mn24_cut.
    Returns (f0_mix, q50, iqr, F_del_mix, F_pr_mix, fp_early_mix, mean_lin_mix).
    """
    n_cells = w_arr.shape[0]
    n_gl = gl_x.shape[0]
    max_s = K_mat.shape[1]
    inv_sqrt2 = 0.7071067811865475
    sqrt_2_over_pi = 0.7978845608028654
    ln10 = 2.302585092994046
    var_obs = (0.15 * ln10) ** 2
    sy2 = sig_y * sig_y
    e_sy2 = math.exp(sy2)
    v2_y = math.log(1.0 + 0.5 * (e_sy2 - 1.0))
    v3_y = math.log(1.0 + (e_sy2 - 1.0) / 3.0)
    ln2 = math.log(2.0)
    ln3 = math.log(3.0)

    F_del_arr = np.zeros(n_cells)
    u_lo = math.log(t_i)
    for c in range(n_cells):
        tau_hi = t_rep_arr[c] - bns_offset_Myr
        if tau_hi <= t_i:
            continue
        u_hi = math.log(tau_hi)
        half_du = 0.5 * (u_hi - u_lo)
        mid_u = 0.5 * (u_hi + u_lo)
        v_esc = v_esc_arr[c]
        rg_fac = r_g_arr[c] * 977.792
        s_rep = s_rep_arr[c]
        acc = 0.0
        for g in range(n_gl):
            u = mid_u + half_du * gl_x[g]
            tau = math.exp(u)
            if mtype_id == 0:
                D_val = (tau ** a1) / n1_norm
            elif mtype_id == 1:
                D_val = ((tau ** a1) / n1_norm + A * (tau ** a2_or_tc) / n2_norm) / (1.0 + A)
            else:
                D_val = ((tau ** a1) / n1_norm + A * (math.exp(-tau / a2_or_tc) / tau) / n2_norm) / (1.0 + A)

            if sigma_kick_kms > 1e-9:
                v_tr = rg_fac / tau
                vc = v_esc if v_esc > v_tr else v_tr
                uu = vc / sigma_kick_kms
                f_ret = math.erf(uu * inv_sqrt2) - sqrt_2_over_pi * uu * math.exp(-0.5 * uu * uu)
            else:
                f_ret = 1.0

            sb_f = s_rep - (bns_offset_Myr + tau) / dt
            if sb_f < 0.0:
                sb_f = 0.0
            sb_lo = int(math.floor(sb_f))
            sb_hi = sb_lo + 1
            if sb_hi >= max_s:
                sb_hi = max_s - 1
            frac = sb_f - sb_lo
            kern = (1.0 - frac) * K_mat[c, sb_lo] + frac * K_mat[c, sb_hi]
            acc += (half_du * gl_w[g]) * tau * D_val * f_ret * kern
        F_del_arr[c] = acc

    wp1 = np.empty(n_cells)
    wp2 = np.empty(n_cells)
    wp3 = np.empty(n_cells)
    wp4 = np.empty(n_cells)
    m1 = np.empty(n_cells)
    m2 = np.empty(n_cells)
    m3 = np.empty(n_cells)
    m4 = np.empty(n_cells)
    is1 = np.empty(n_cells)
    is2 = np.empty(n_cells)
    is3 = np.empty(n_cells)
    is4 = np.empty(n_cells)

    f0_mix = 0.0
    F_del_mix = 0.0
    F_pr_mix = 0.0
    eff_mix = 0.0
    eff_pr_mix = 0.0
    mean_lin_mix = 0.0

    for c in range(n_cells):
        wc = w_arr[c]
        fd = F_del_arr[c]
        fp = F_pr_arr[c]
        eff_b = (1.0 - f_p0) * fd
        eff_p = f_p0 * fp
        eff_t = eff_b + eff_p
        F_del_mix += wc * fd
        F_pr_mix += wc * fp
        eff_mix += wc * eff_t
        eff_pr_mix += wc * eff_p
        mean_X = eff_t / f_Fe_CC_z0
        if mean_X < 1e-12:
            mean_X = 1e-12
        mean_lin_mix += wc * mean_X

        lam = lam_0 * ncc_scale_arr[c] * eff_t
        if lam < 1e-9:
            lam = 1e-9
        unit_X = mean_X / lam
        ln_u = math.log(unit_X)

        p0 = math.exp(-lam)
        p1 = p0 * lam
        p2 = p1 * lam * 0.5
        p3 = p2 * lam / 3.0
        p4p = 1.0 - p0 - p1 - p2 - p3
        if p4p < 0.0:
            p4p = 0.0

        f0_mix += wc * p0
        wp1[c] = wc * p1
        wp2[c] = wc * p2
        wp3[c] = wc * p3
        wp4[c] = wc * p4p
        v_ex = var_obs + var_ln_fe_arr[c]

        m1[c] = ln_u - 0.5 * sy2
        is1[c] = inv_sqrt2 / math.sqrt(sy2 + v_ex)
        m2[c] = ln_u + ln2 - 0.5 * v2_y
        is2[c] = inv_sqrt2 / math.sqrt(v2_y + v_ex)
        m3[c] = ln_u + ln3 - 0.5 * v3_y
        is3[c] = inv_sqrt2 / math.sqrt(v3_y + v_ex)

        if p4p > 1e-12:
            en4 = (lam - p1 - 2.0 * p2 - 3.0 * p3) / p4p
            if en4 < 4.0:
                en4 = 4.0
            en2_4 = (lam + lam * lam - p1 - 4.0 * p2 - 9.0 * p3) / p4p
            if en2_4 < 16.0:
                en2_4 = 16.0
            es2_4 = en4 * (e_sy2 - 1.0) + en2_4
            cv2_4 = es2_4 / (en4 * en4) - 1.0
            if cv2_4 < 1e-6:
                cv2_4 = 1e-6
            v4_y = math.log(1.0 + cv2_4)
            m4[c] = ln_u + math.log(en4) - 0.5 * v4_y
            is4[c] = inv_sqrt2 / math.sqrt(v4_y + v_ex)
        else:
            m4[c] = 0.0
            is4[c] = 1.0

    fp_early_mix = eff_pr_mix / eff_mix if eff_mix > 1e-30 else f_p0

    # Solve quantiles q50, q25, q75 via 16-step bisection (<2e-4 dex precision)
    qs = np.array([0.50, 0.25, 0.75])
    out_q = np.array([-99.0, -99.0, -99.0])
    for qi in range(3):
        q = qs[qi]
        if f0_mix >= q - 1e-6:
            out_q[qi] = -99.0
            continue
        lo = -3.5
        hi = 2.5
        if qi == 1 and out_q[0] > -50.0:
            hi = out_q[0]
        elif qi == 2 and out_q[0] > -50.0:
            lo = out_q[0]
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            xl = mid * ln10
            s_cdf = 0.0
            for c in range(n_cells):
                s_cdf += (
                    wp1[c] * (1.0 + math.erf((xl - m1[c]) * is1[c]))
                    + wp2[c] * (1.0 + math.erf((xl - m2[c]) * is2[c]))
                    + wp3[c] * (1.0 + math.erf((xl - m3[c]) * is3[c]))
                )
                if wp4[c] > 0.0:
                    s_cdf += wp4[c] * (1.0 + math.erf((xl - m4[c]) * is4[c]))
            cdf_val = f0_mix + 0.5 * s_cdf
            if cdf_val < q:
                lo = mid
            else:
                hi = mid
        out_q[qi] = 0.5 * (lo + hi)

    q50 = out_q[0]
    iqr = (out_q[2] - out_q[1]) if (out_q[1] > -50.0 and out_q[2] > -50.0) else 9.99
    return f0_mix, q50, iqr, F_del_mix, F_pr_mix, fp_early_mix, mean_lin_mix


def precompute_halo_cells(tau_SF_ref_Myr=8000.0, t_cc_Myr=8.0, t_prompt_Myr=10.0,
                          M_mix_ref=4.0e7, n_m=8, n_t=8, n_gl=20):
    """
    Integrate deterministic proto-halo trajectories matching stochastic_halo_gce.py
    over n_m Gauss-Legendre M_gal nodes x n_t equal-weight metallicity strata in [-4.0, -2.5].
    """
    Z_Fe_sun = 1.30e-3
    y_Fe_CC = 0.058
    N_CC_per_Msun = 0.010
    y_Fe_Ia = 0.70
    N_Ia_per_Msun = 0.0031
    W_outflow = 8.0
    dt = 0.5
    t_end = 1200.0
    n_steps = int(t_end / dt)
    t_arr = (np.arange(n_steps) + 0.5) * dt
    ia_norm = (13000.0 ** (-0.1) - 40.0 ** (-0.1)) / (-0.1)
    d_ia = np.where(t_arr >= 40.0, (t_arr ** (-1.1)) / ia_norm, 0.0) * dt

    gl_m_x, gl_m_w = np.polynomial.legendre.leggauss(n_m)
    s_lo, s_hi = np.sqrt(1e5), np.sqrt(1e9)
    s_nodes = 0.5 * (s_hi - s_lo) * gl_m_x + 0.5 * (s_hi + s_lo)
    wm_nodes = 0.5 * gl_m_w
    M_gal_nodes = s_nodes ** 2
    N_CC_ref = M_mix_ref * Z_Fe_sun * (10.0 ** (-2.7)) / y_Fe_CC

    cells = []
    for i in range(n_m):
        M_gal = M_gal_nodes[i]
        m7 = M_gal / 1.0e7
        tau_SF = tau_SF_ref_Myr * (m7 ** (-0.3))
        v_esc, r_g = protohalo_properties(M_gal)
        M_gas0 = max(min(M_mix_ref, 10.0 * M_gal), 5.0e4)
        t_quench = min(t_end, 450.0 * (m7 ** 0.20))

        mg = M_gas0
        mfe = M_gas0 * Z_Fe_sun * (10.0 ** (-4.5))
        fe_sched = np.zeros(n_steps)
        ncc_step = np.zeros(n_steps)
        mg_arr = np.zeros(n_steps)
        feh_arr = np.full(n_steps, -99.0)
        dm_arr = np.zeros(n_steps)
        fe_tot_arr = np.zeros(n_steps)
        s_last = 0
        for s in range(n_steps):
            t_now = t_arr[s]
            if t_now > t_quench or mg <= 0.05 * M_gas0:
                break
            mfe += fe_sched[s]
            feh_now = np.log10(max((mfe / mg) / Z_Fe_sun, 1e-12))
            dm = (mg / tau_SF) * (1.0 - np.exp(-t_now / 30.0)) * dt
            mg_arr[s] = mg
            feh_arr[s] = feh_now
            dm_arr[s] = dm
            fe_tot_arr[s] = mfe
            ncc = N_CC_per_Msun * dm
            ncc_step[s] = ncc
            s_cc = s + int(round(t_cc_Myr / dt))
            if s_cc == s:
                mfe += ncc * y_Fe_CC
            elif s_cc < n_steps:
                fe_sched[s_cc] += ncc * y_Fe_CC
            if s < n_steps - 1:
                fe_sched[s:] += (N_Ia_per_Msun * dm * y_Fe_Ia) * d_ia[:n_steps - s]
            fr = min((1.0 + W_outflow) * (dm / max(mg, 1.0)), 0.5)
            mg *= (1.0 - fr)
            mfe *= (1.0 - fr)
            s_last = s
            if feh_now > -2.4:
                break

        mk = (feh_arr[:s_last + 1] >= -4.0) & (feh_arr[:s_last + 1] < -2.5)
        idxs = np.where(mk)[0]
        if len(idxs) == 0:
            continue
        w_sub = dm_arr[idxs]
        cw = np.cumsum(w_sub) / np.sum(w_sub)
        edges = np.linspace(0.0, 1.0, n_t + 1)
        cum_ncc_per_mg = np.cumsum(ncc_step[:s_last + 1] / np.maximum(mg_arr[:s_last + 1], 1.0))

        for j in range(n_t):
            b_idx = idxs[(cw >= edges[j]) & (cw <= edges[j + 1] + 1e-12)]
            if len(b_idx) == 0:
                continue
            w_bin = wm_nodes[i] * float(np.sum(dm_arr[b_idx]))
            s_rep = int(round(np.sum(b_idx * dm_arr[b_idx]) / np.sum(dm_arr[b_idx])))
            z_fe_cc_units = (fe_tot_arr[s_rep] / mg_arr[s_rep]) / y_Fe_CC
            ncc_eff = fe_tot_arr[s_rep] / y_Fe_CC
            tau_p_grid = np.linspace(0.5 * t_prompt_Myr, 1.5 * t_prompt_Myr, 21)
            F_pr_cell = float(np.mean([
                cum_ncc_per_mg[s_rep - int(round(tp / dt))] / max(z_fe_cc_units, 1e-30)
                if s_rep >= int(round(tp / dt)) else 0.0
                for tp in tau_p_grid
            ]))
            cells.append((
                w_bin,
                ncc_eff / N_CC_ref,
                np.log(1.0 + np.exp(0.35 ** 2) / max(ncc_eff, 1.0)),
                F_pr_cell,
                v_esc,
                r_g,
                t_arr[s_rep],
                s_rep,
                cum_ncc_per_mg[:s_rep + 1] / max(z_fe_cc_units, 1e-30),
            ))

    w_tot = sum(c[0] for c in cells)
    max_s = max(c[7] for c in cells) + 1
    K_mat = np.zeros((len(cells), max_s), dtype=np.float64)
    for k, c in enumerate(cells):
        K_mat[k, :len(c[8])] = c[8]
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    return (
        np.array([c[0] / w_tot for c in cells], dtype=np.float64),
        np.array([c[1] for c in cells], dtype=np.float64),
        np.array([c[2] for c in cells], dtype=np.float64),
        np.array([c[3] for c in cells], dtype=np.float64),
        np.array([c[4] for c in cells], dtype=np.float64),
        np.array([c[5] for c in cells], dtype=np.float64),
        np.array([c[6] for c in cells], dtype=np.float64),
        np.array([c[7] for c in cells], dtype=np.int64),
        K_mat,
        gl_x.astype(np.float64),
        gl_w.astype(np.float64),
        dt,
    )


# ---------------------------------------------------------------------------
# Joint Multi-Constraint Posterior Builder (Validated Exact Mixture + Legacy Audit)
# ---------------------------------------------------------------------------
def build_joint_semianalytic_model(mn24, bb16, dtd_family="mn24_2pl",
                                   use_pulsar_like=True, use_sgrb_prior=False,
                                   sigma_kick_kms=50.0, tau_SF_halo_Myr=8000.0,
                                   sigma_nuc_dex=0.0, halo_dataset="RPA_full",
                                   N_Ia_disk=0.0031, f_Fe_CC_halo=0.40,
                                   t_cc_Myr=8.0, bns_offset_Myr=8.0,
                                   flat_early_prior=False, use_legacy_single_epoch=False):
    """
    Construct joint log-posterior over:
      - 18 Galactic DNS pulsars (Maoz & Nakar 2024 exact unbinned Poisson likelihood)
      - 9 Battistini & Bensby (2016) disk [Eu/Fe] bins (362 stars, exact 4-pt GL GCE)
      - Early halo [Fe/H] < -2.5 statistics via the validated Numba exact mixture
        compound-Poisson halo model (or legacy single-epoch approximation when
        use_legacy_single_epoch=True for before/after diagnostic comparison).
      - Optional flat_early_prior=True samples f_prompt([Fe/H]<-2.5) ~ U(0,1) directly.
    """
    tau_obs_Gyr = np.array([p["tau_gw_Gyr"] for p in mn24["pulsars"]], dtype=float)
    gl128_x, gl128_w = np.polynomial.legendre.leggauss(96)
    u_dns = 0.5 * (np.log(6.0e5) - np.log(0.04)) * gl128_x + 0.5 * (np.log(6.0e5) + np.log(0.04))
    du_dns = 0.5 * (np.log(6.0e5) - np.log(0.04)) * gl128_w
    t_dns_grid = np.exp(u_dns)
    dt_dns_w = du_dns * t_dns_grid
    t0_Gyr = 10.0

    # Exact 4-pt GL disk GCE precomputation (verified <1e-3 against pulsar_and_disk.eval_disk_chi2)
    dt_d = 20.0
    t_d = np.arange(0.5 * dt_d, 13000.0, dt_d)
    n_d = len(t_d)
    sfr_d = disk_sfh(t_d, mode="two_disk")
    nfft_d = 1 << (2 * n_d - 1).bit_length()
    F_sfr_d = np.fft.rfft(sfr_d, n=nfft_d)
    gl4_x, gl4_w = np.polynomial.legendre.leggauss(4)
    tau_d_sub = (np.arange(n_d, dtype=float)[:, None] + 0.5 * (gl4_x[None, :] + 1.0)) * dt_d
    w_d_sub = 0.5 * gl4_w[None, :]

    d_ia_sub = np.where(tau_d_sub >= 40.0, tau_d_sub ** (-1.1), 0.0)
    d_ia = np.sum(d_ia_sub * w_d_sub, axis=1)
    d_ia /= np.sum(d_ia) * dt_d
    R_ia = N_Ia_disk * np.fft.irfft(F_sfr_d * np.fft.rfft(d_ia, n=nfft_d), n=nfft_d)[:n_d] * dt_d
    M_Fe_cc = np.cumsum(0.010 * sfr_d * 0.058) * dt_d
    M_Fe_ia = np.cumsum(R_ia * 0.70) * dt_d
    M_Fe_d = M_Fe_cc + M_Fe_ia
    idx_sun = int(np.argmin(np.abs(t_d - 10200.0)))
    Fe_H_d = np.log10(np.maximum(M_Fe_d / M_Fe_d[idx_sun], 1e-12))

    d_pr_sub = np.where((tau_d_sub >= 3.0) & (tau_d_sub <= 23.0), 1.0, 0.0)
    d_pr = np.sum(d_pr_sub * w_d_sub, axis=1)
    d_pr /= np.sum(d_pr) * dt_d
    R_pr_d = np.fft.irfft(F_sfr_d * np.fft.rfft(d_pr, n=nfft_d), n=nfft_d)[:n_d] * dt_d
    M_Eu_pr_raw = np.cumsum(R_pr_d) * dt_d
    M_Eu_pr_d = M_Eu_pr_raw / max(M_Eu_pr_raw[idx_sun], 1e-30)

    bins = bb16["binned_sequence"]
    feh_obs_d = np.array([b["FeH_mean"] for b in bins])
    eu_obs_d = np.array([b["EuFe_mean"] for b in bins])
    eu_err_d = np.hypot([b["EuFe_sem"] for b in bins], 0.03)
    w_disk = 1.0 / (eu_err_d ** 2)
    zp_inv_var = 1.0 / (0.05 ** 2)
    bin_idx = np.clip(np.searchsorted(Fe_H_d, feh_obs_d), 1, n_d - 1)
    bin_frac = np.clip(
        (feh_obs_d - Fe_H_d[bin_idx - 1]) / np.maximum(Fe_H_d[bin_idx] - Fe_H_d[bin_idx - 1], 1e-12),
        0.0, 1.0,
    )
    cum_sfr = np.cumsum(sfr_d) * (dt_d * dt_d)
    need_k = np.unique(np.concatenate([bin_idx - 1, bin_idx, [idx_sun]]))
    k_to_pos = {int(k): p for p, k in enumerate(need_k)}
    C_mat = np.zeros((len(need_k), n_d))
    for p, k in enumerate(need_k):
        C_mat[p, :k + 1] = cum_sfr[k::-1]
    p_lo = np.array([k_to_pos[int(k)] for k in bin_idx - 1])
    p_hi = np.array([k_to_pos[int(k)] for k in bin_idx])
    p_sun = k_to_pos[idx_sun]
    fe_ratio_lo = M_Fe_d[bin_idx - 1] / M_Fe_d[idx_sun]
    fe_ratio_hi = M_Fe_d[bin_idx] / M_Fe_d[idx_sun]
    pr_lo = M_Eu_pr_d[bin_idx - 1]
    pr_hi = M_Eu_pr_d[bin_idx]

    # Halo precomputation: either exact mixture OR legacy single-epoch (for diagnostic audit)
    if not use_legacy_single_epoch:
        halo_arrs = precompute_halo_cells(tau_SF_halo_Myr, t_cc_Myr=t_cc_Myr, t_prompt_Myr=10.0)
        F_pr_bar = float(np.sum(halo_arrs[0] * halo_arrs[3]))
    else:
        s_nodes_leg = np.linspace(np.sqrt(1e5), np.sqrt(1e9), 9)
        M_gal_leg = s_nodes_leg ** 2
        t_star_leg = 20.0 + 0.00447 * tau_SF_halo_Myr * ((M_gal_leg / 1.0e7) ** (-0.3))
        w_leg = np.ones_like(M_gal_leg) / len(M_gal_leg)
        v_esc_leg = np.array([protohalo_properties(mg)[0] for mg in M_gal_leg])
        r_g_leg = np.array([protohalo_properties(mg)[1] for mg in M_gal_leg])
        gl48_x, gl48_w = np.polynomial.legendre.leggauss(48)

    def eval_fast_dns_chi2(t_i_Gyr, mtype, a1, a2_or_tc, A):
        def _pl_dn(t_arr, a):
            if abs(a + 1.0) < 1e-7:
                return np.log((t_arr + t0_Gyr) / t_arr)
            return ((t_arr + t0_Gyr) ** (a + 1.0) - (t_arr ** (a + 1.0))) / (a + 1.0)

        def eval_u(t_arr):
            if mtype == "single_pl":
                return _pl_dn(t_arr, a1)
            elif mtype == "mn24_2pl":
                return _pl_dn(t_arr, a1) / _pl_norm(a1, t_i_Gyr, t0_Gyr) + A * _pl_dn(t_arr, a2_or_tc) / _pl_norm(a2_or_tc, t_i_Gyr, t0_Gyr)
            else:
                tc_Gyr = a2_or_tc * 1e-3
                n2 = float(exp1(t_i_Gyr / tc_Gyr) - exp1(t0_Gyr / tc_Gyr))
                return _pl_dn(t_arr, a1) / _pl_norm(a1, t_i_Gyr, t0_Gyr) + A * (exp1(t_arr / tc_Gyr) - exp1((t_arr + t0_Gyr) / tc_Gyr)) / max(n2, 1e-30)

        norm = float(np.sum(dt_dns_w * eval_u(t_dns_grid)))
        if norm <= 0.0 or not np.isfinite(norm):
            return 1e6
        p_obs = eval_u(tau_obs_Gyr) / norm
        if np.any(p_obs <= 0.0):
            return 1e6
        ll = float(np.sum(np.log(p_obs)))
        return max(0.0, -2.0 * (ll - (-108.767)))

    def eval_fast_disk_chi2(t_i, mtype, a1, a2_or_tc, A, f_p0):
        mk = tau_d_sub >= t_i
        d_sub = np.zeros_like(tau_d_sub)
        ts = tau_d_sub[mk]
        if mtype == "single_pl":
            d_sub[mk] = (ts ** a1) / _pl_norm(a1, t_i, T_MAX_MYR)
        elif mtype == "mn24_2pl":
            d_sub[mk] = ((ts ** a1) / _pl_norm(a1, t_i, T_MAX_MYR) + A * (ts ** a2_or_tc) / _pl_norm(a2_or_tc, t_i, T_MAX_MYR)) / (1.0 + A)
        else:
            n2 = float(exp1(t_i / a2_or_tc) - exp1(T_MAX_MYR / a2_or_tc))
            d_sub[mk] = ((ts ** a1) / _pl_norm(a1, t_i, T_MAX_MYR) + A * (np.exp(-ts / a2_or_tc) / ts) / max(n2, 1e-30)) / (1.0 + A)
        d_bns = np.sum(d_sub * w_d_sub, axis=1)
        sb = np.sum(d_bns) * dt_d
        if sb > 0:
            d_bns /= sb
        M_bns_need = C_mat @ d_bns
        b_norm = max(M_bns_need[p_sun], 1e-30)
        eu_lo = ((1.0 - f_p0) * (M_bns_need[p_lo] / b_norm) + f_p0 * pr_lo) / fe_ratio_lo
        eu_hi = ((1.0 - f_p0) * (M_bns_need[p_hi] / b_norm) + f_p0 * pr_hi) / fe_ratio_hi
        eu_mod = (1.0 - bin_frac) * np.log10(np.maximum(eu_lo, 1e-12)) + bin_frac * np.log10(np.maximum(eu_hi, 1e-12))
        d0 = float(np.sum(w_disk * (eu_obs_d - eu_mod)) / (np.sum(w_disk) + zp_inv_var))
        return float(np.sum(w_disk * ((eu_obs_d - (eu_mod + d0)) ** 2)) + (d0 * d0) * zp_inv_var)

    # Exact consistency self-check against pulsar_and_disk.eval_disk_chi2
    if dtd_family == "mn24_2pl" and abs(N_Ia_disk - 0.0031) < 1e-6 and not use_legacy_single_epoch:
        _c_fast = eval_fast_disk_chi2(10.0, "mn24_2pl", -1.073, -2.337, 388.4, 0.3)
        _c_ref = eval_disk_chi2(bb16, "mn24_2pl", {"alpha1": -1.073, "alpha2": -2.337, "A": 388.4, "t_i": 10.0},
                                f_prompt_z0=0.3, dt_Myr=20.0, t_sun_Myr=10200.0)["chi2_disk"]
        assert abs(_c_fast - _c_ref) < 1e-3, f"Fast vs exact disk chi2 mismatch: {_c_fast} vs {_c_ref}"

    def eval_neg_log_post(theta_dict):
        t_i = 10.0 ** theta_dict["log10_ti_Myr"]
        lam_0 = 10.0 ** theta_dict["log10_lam_0"]
        sig_y = theta_dict["sigma_ln_y"]

        if dtd_family == "mn24_2pl":
            a1, a2_tc, A = theta_dict["alpha1"], theta_dict["alpha2"], 10.0 ** theta_dict["log10_A"]
            mtype, mid = "mn24_2pl", 1
            n1_m = _pl_norm(a1, t_i, T_MAX_MYR)
            n2_m = _pl_norm(a2_tc, t_i, T_MAX_MYR)
        elif dtd_family == "mn24_cut":
            a1, a2_tc, A = theta_dict["alpha1"], 10.0 ** theta_dict["log10_tau_cut_Myr"], 10.0 ** theta_dict["log10_A"]
            mtype, mid = "mn24_cut", 2
            n1_m = _pl_norm(a1, t_i, T_MAX_MYR)
            n2_m = max(float(exp1(t_i / a2_tc) - exp1(T_MAX_MYR / a2_tc)), 1e-30)
        else:
            a1, a2_tc, A = theta_dict["alpha"], 0.0, 0.0
            mtype, mid = "single_pl", 0
            n1_m = _pl_norm(a1, t_i, T_MAX_MYR)
            n2_m = 1.0

        if not use_legacy_single_epoch:
            if flat_early_prior:
                f_pe_in = theta_dict["f_prompt_early"]
                _, _, _, F_del_tmp, _, _, _ = _eval_mixture_halo_numba(
                    t_i, mid, a1, a2_tc, A, n1_m, n2_m, 0.0, lam_0, sig_y,
                    sigma_kick_kms, bns_offset_Myr, f_Fe_CC_halo, halo_arrs[11], *halo_arrs[:11],
                )
                denom = (1.0 - f_pe_in) * F_pr_bar + f_pe_in * F_del_tmp
                f_p0 = (f_pe_in * F_del_tmp) / max(denom, 1e-30)
            else:
                f_p0 = theta_dict["f_prompt_z0"]

            f0_mod, med_raw, iqr_raw, F_del, _, f_prompt_early, mean_lin_h = _eval_mixture_halo_numba(
                t_i, mid, a1, a2_tc, A, n1_m, n2_m, f_p0, lam_0, sig_y,
                sigma_kick_kms, bns_offset_Myr, f_Fe_CC_halo, halo_arrs[11], *halo_arrs[:11],
            )
            med_mod = max(float(med_raw), -2.5)
            iqr_mod = float(iqr_raw) if (np.isfinite(iqr_raw) and iqr_raw < 9.0) else 3.0
        else:
            f_p0 = theta_dict["f_prompt_z0"]
            active = t_star_leg > t_i
            if not np.any(active):
                F_del = 0.0
            else:
                u_lo = np.log(t_i)
                u_hi = np.log(t_star_leg[active])[:, None]
                u = 0.5 * (u_hi - u_lo) * gl48_x[None, :] + 0.5 * (u_hi + u_lo)
                du = 0.5 * (u_hi - u_lo) * gl48_w[None, :]
                tau = np.exp(u)
                if mtype == "single_pl":
                    D_val = (tau ** a1) / n1_m
                elif mtype == "mn24_2pl":
                    D_val = ((tau ** a1) / n1_m + A * (tau ** a2_tc) / n2_m) / (1.0 + A)
                else:
                    D_val = ((tau ** a1) / n1_m + A * (np.exp(-tau / a2_tc) / tau) / n2_m) / (1.0 + A)
                if sigma_kick_kms > 1e-9:
                    v_tr = (r_g_leg[active, None] * 977.792) / tau
                    vc = np.maximum(v_esc_leg[active, None], v_tr)
                    uu = vc / sigma_kick_kms
                    f_ret = erf(uu / np.sqrt(2.0)) - np.sqrt(2.0 / np.pi) * uu * np.exp(-0.5 * uu * uu)
                else:
                    f_ret = 1.0
                kern = 1.0 - tau / t_star_leg[active, None]
                F_del = float(np.sum(w_leg[active] * np.sum(du * tau * D_val * f_ret * kern, axis=1)))

            F_pr = 0.88
            eff_eu = (1.0 - f_p0) * F_del + f_p0 * F_pr
            f_prompt_early = (f_p0 * F_pr) / max(eff_eu, 1e-30)
            lam_r = max(lam_0 * eff_eu, 1e-6)
            mean_lin_h = max(eff_eu / f_Fe_CC_halo, 1e-6)
            f0_mod = float(np.exp(-lam_r))
            cv2 = np.exp(sig_y * sig_y) / lam_r
            sig_ln_tot = np.sqrt(np.log(1.0 + cv2) + (0.15 * np.log(10.0)) ** 2)

            def norm_ppf(p):
                return np.sqrt(2.0) * erfinv(2.0 * np.clip(p, 1e-7, 1.0 - 1e-7) - 1.0)

            if f0_mod >= 0.49:
                med_mod = -2.5
                iqr_mod = 3.0
            else:
                mu_ln_det = np.log(mean_lin_h / max(1.0 - f0_mod, 1e-6)) - 0.5 * np.log(1.0 + cv2)
                q50_ln = mu_ln_det + sig_ln_tot * norm_ppf((0.50 - f0_mod) / (1.0 - f0_mod))
                q75_ln = mu_ln_det + sig_ln_tot * norm_ppf((0.75 - f0_mod) / (1.0 - f0_mod))
                med_mod = float(q50_ln / np.log(10.0))
                if f0_mod >= 0.24:
                    iqr_mod = 2.5
                else:
                    q25_ln = mu_ln_det + sig_ln_tot * norm_ppf((0.25 - f0_mod) / (1.0 - f0_mod))
                    iqr_mod = float((q75_ln - q25_ln) / np.log(10.0))

        chi2_dns = eval_fast_dns_chi2(t_i * 1e-3, mtype, a1, a2_tc, A) if use_pulsar_like else 0.0
        chi2_disk = eval_fast_disk_chi2(t_i, mtype, a1, a2_tc, A, f_p0)

        if halo_dataset == "RPA_full":
            obs_med, err_med = 0.30, np.hypot(0.10, sigma_nuc_dex)
            obs_iqr, err_iqr_hi, err_iqr_lo = 0.50, 0.15, 0.10
            obs_f0, err_f0_hi = 0.04, 0.10
        else:
            obs_med, err_med = 0.20, np.hypot(0.20, sigma_nuc_dex)
            obs_iqr, err_iqr_hi, err_iqr_lo = 0.38, 0.51, 0.14
            obs_f0, err_f0_hi = 0.04, 0.11

        chi2_med = ((med_mod - obs_med) / err_med) ** 2
        err_iqr = err_iqr_hi if iqr_mod >= obs_iqr else err_iqr_lo
        chi2_iqr = ((iqr_mod - obs_iqr) / err_iqr) ** 2
        chi2_f0 = (((f0_mod - obs_f0) / err_f0_hi) ** 2) if f0_mod > obs_f0 else 0.0
        chi2_halo = float(chi2_med + chi2_iqr + chi2_f0)

        chi2_sgrb = 0.0
        if use_sgrb_prior and dtd_family == "single_pl":
            chi2_sgrb = ((theta_dict["alpha"] - (-1.83)) / 0.37) ** 2 + ((t_i - 184.0) / 73.0) ** 2

        return {
            "chi2_tot": float(chi2_dns + chi2_disk + chi2_halo + chi2_sgrb),
            "chi2_dns": float(chi2_dns),
            "chi2_disk": float(chi2_disk),
            "chi2_halo": float(chi2_halo),
            "chi2_sgrb": float(chi2_sgrb),
            "F_delay_halo": float(F_del),
            "f_prompt_z0": float(f_p0),
            "f_prompt_early": float(f_prompt_early),
            "med_halo_pred": float(med_mod),
            "iqr_halo_pred": float(iqr_mod),
            "f0_halo_pred": float(f0_mod),
            "mean_lin_halo_pred": float(mean_lin_h),
        }

    return eval_neg_log_post


def run_adaptive_mcmc(eval_fn, free_specs, fixed_params, x_init, n_chains=4,
                      n_steps=80000, burn_frac=0.25, seed=2026):
    """Multi-chain Adaptive Metropolis MCMC with split-Rhat and FFT bulk ESS."""
    names = [s[0] for s in free_specs]
    bounds = np.array([(s[1], s[2]) for s in free_specs], dtype=float)
    d = len(names)
    span = bounds[:, 1] - bounds[:, 0]

    def log_post(v):
        if np.any(v < bounds[:, 0]) or np.any(v > bounds[:, 1]):
            return -np.inf
        p = dict(fixed_params)
        for nm, val in zip(names, v):
            p[nm] = float(val)
        return -0.5 * eval_fn(p)["chi2_tot"]

    rng = np.random.default_rng(seed)
    n_burn = int(n_steps * burn_frac)
    n_keep = n_steps - n_burn
    chains = np.zeros((n_chains, n_keep, d))
    acc_rates = []
    scale_opt = (2.38 ** 2) / max(d, 1)

    for c in range(n_chains):
        cur = np.clip(x_init + rng.normal(0.0, 0.05 * span), bounds[:, 0] + 1e-6 * span, bounds[:, 1] - 1e-6 * span)
        cur_lp = log_post(cur)
        cov = np.diag((0.03 * span) ** 2)
        chol = np.linalg.cholesky(cov)
        n_acc = 0
        buf = np.zeros((n_burn, d))
        for t in range(n_steps):
            prop = cur + chol @ rng.normal(0.0, 1.0, size=d)
            lp = log_post(prop)
            if lp >= cur_lp or np.log(rng.random()) < (lp - cur_lp):
                cur = prop
                cur_lp = lp
                n_acc += 1
            if t < n_burn:
                buf[t] = cur
                if t >= 300 and t % 150 == 0:
                    emp_cov = np.cov(buf[:t + 1], rowvar=False)
                    if d == 1:
                        emp_cov = np.array([[float(emp_cov)]])
                    cov = scale_opt * (emp_cov + 1e-6 * np.diag(span ** 2))
                    chol = np.linalg.cholesky(cov)
            else:
                chains[c, t - n_burn] = cur
        acc_rates.append(n_acc / n_steps)

    # Split-Rhat
    half = n_keep // 2
    sub = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
    n_sub = sub.shape[1]
    W = np.mean(np.var(sub, axis=1, ddof=1), axis=0)
    B = n_sub * np.var(np.mean(sub, axis=1), axis=0, ddof=1)
    var_hat = ((n_sub - 1.0) / n_sub) * W + (1.0 / n_sub) * B
    rhat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))

    # Bulk ESS via FFT autocorrelation
    ess = np.zeros(d)
    for j in range(d):
        taus = []
        for c in range(n_chains):
            x = chains[c, :, j] - np.mean(chains[c, :, j])
            v = np.var(x)
            if v < 1e-30:
                taus.append(1.0)
                continue
            nfft = 1 << (2 * len(x) - 1).bit_length()
            f = np.fft.rfft(x, n=nfft)
            acf = np.fft.irfft(f * np.conj(f), n=nfft)[:len(x)] / (len(x) * v)
            s_rho = 0.0
            for k in range(1, min(len(x) // 2, 2000), 2):
                pair = acf[k] + acf[k + 1]
                if pair <= 0.0:
                    break
                s_rho += pair
            taus.append(max(1.0, 1.0 + 2.0 * s_rho))
        ess[j] = (n_chains * n_keep) / np.mean(taus)

    flat = chains.reshape(-1, d)
    summary = {}
    for j, nm in enumerate(names):
        q = np.percentile(flat[:, j], [2.5, 16.0, 50.0, 84.0, 97.5])
        summary[nm] = {
            "mean": float(np.mean(flat[:, j])),
            "std": float(np.std(flat[:, j], ddof=1)),
            "q025": float(q[0]), "q16": float(q[1]), "median": float(q[2]),
            "q84": float(q[3]), "q975": float(q[4]),
            "rhat": float(rhat[j]), "ess": float(ess[j]),
        }
    return {
        "n_chains": n_chains, "n_steps_per_chain": n_steps,
        "acc_rate_mean": float(np.mean(acc_rates)),
        "max_rhat": float(np.max(rhat)), "min_ess": float(np.min(ess)),
        "params": summary, "samples": flat,
    }


def summarize_prior_and_derived(eval_fn, fspec, fx, mc_obj, n_prior=20000, seed=9090):
    """Sample n_prior exact draws from the MCMC prior AND evaluate derived quantities on posterior."""
    rng = np.random.default_rng(seed)
    names = [s[0] for s in fspec]
    pr_arrs = {"f_prompt_z0": [], "f_prompt_early": [], "F_delay_halo": [], "t_i_Myr": []}
    for _ in range(n_prior):
        p = dict(fx)
        for nm, lo, hi, _ in fspec:
            p[nm] = float(rng.uniform(lo, hi))
        d = eval_fn(p)
        pr_arrs["f_prompt_z0"].append(d["f_prompt_z0"])
        pr_arrs["f_prompt_early"].append(d["f_prompt_early"])
        pr_arrs["F_delay_halo"].append(d["F_delay_halo"])
        pr_arrs["t_i_Myr"].append(10.0 ** p["log10_ti_Myr"])

    thin_step = max(1, len(mc_obj["samples"]) // 6000)
    thin = mc_obj["samples"][::thin_step]
    po_arrs = {"f_prompt_z0": [], "f_prompt_early": [], "F_delay_halo": [], "t_i_Myr": []}
    for row in thin:
        p = dict(fx)
        for nm, val in zip(names, row):
            p[nm] = float(val)
        d = eval_fn(p)
        po_arrs["f_prompt_z0"].append(d["f_prompt_z0"])
        po_arrs["f_prompt_early"].append(d["f_prompt_early"])
        po_arrs["F_delay_halo"].append(d["F_delay_halo"])
        po_arrs["t_i_Myr"].append(10.0 ** p["log10_ti_Myr"])

    def _quant(arr):
        q = np.percentile(arr, [2.5, 16.0, 50.0, 84.0, 97.5])
        return {"q025": float(q[0]), "q16": float(q[1]), "median": float(q[2]), "q84": float(q[3]), "q975": float(q[4])}

    return (
        {k: _quant(v) for k, v in pr_arrs.items()},
        {k: _quant(v) for k, v in po_arrs.items()},
    )


def main():
    t0 = time.time()
    mcmc_only = "--mcmc-only" in sys.argv
    mn24, rpa, bb16, mm = load_pc002889_data()

    if mcmc_only and os.path.exists(RESULTS_PATH):
        prev = json.load(open(RESULTS_PATH))
        ana_res = prev["analytic_theorems"]
        pd_res = prev["pulsar_and_disk"]
        stoch_conv = prev["stochastic_convergence_and_limits"]
        phase_2d = prev["mn24_bns_only_phase_diagram_2d"]
        boundary_sweep = prev["bns_only_boundary_parameter_sweep"]
        channel_tests = prev["channel_comparison_stochastic"]
        print("=== Reusing Steps 1-5 from results_summary.json (--mcmc-only) ===")
    else:
        print("=== STEP 1: Exact Analytic Theorems 1 & 2 + Quadrature Convergence ===")
        ana_res = run_analytic_verification()

        print("\n=== STEP 2: Live 18-DNS Pulsar Likelihood & Battistini+16 Disk Benchmarks ===")
        pd_res = run_pulsar_and_disk_benchmarks()
        dns_2pl = pd_res["dns_pulsar_fits"]["mn24_2pl_ti10Myr"]
        dns_cut = pd_res["dns_pulsar_fits"]["mn24_cut_ti10Myr"]
        print(f"  DNS 2-PL (10 Myr): a1={dns_2pl['alpha1']:.3f}, a2={dns_2pl['alpha2']:.3f}, A={dns_2pl['A']:.1f}, dAIC={dns_2pl['Delta_AIC_vs_1PL']:.2f}")
        print(f"  DNS Cut  (10 Myr): a1={dns_cut['alpha1']:.3f}, tau_cut={dns_cut['tau_cut_Myr']:.1f} Myr, A={dns_cut['A']:.1f}, dAIC={dns_cut['Delta_AIC_vs_1PL']:.2f}")

        print("\n=== STEP 3: Hierarchical Stochastic Multi-Halo Convergence & Brauer+21 Limit (Causal) ===")
        stoch_conv = run_stochastic_convergence_and_limits()
        for k, v in stoch_conv["convergence_N_halo"].items():
            print(f"  N_halo={k:4s}: f0={v['f0_exact']:.4f} med={v['median_EuFe_all']:+.4f} IQR={v['IQR_Eu_all']:.4f}")
        for k, v in stoch_conv["convergence_dt_Myr"].items():
            print(f"  dt={k:4s} Myr: f0={v['f0_exact']:.4f} med={v['median_EuFe_all']:+.4f} IQR={v['IQR_Eu_all']:.4f}")

        print("\n=== STEP 4: Causal BNS-Only 2D Phase Diagram & Full Parameter-Space Boundary Sweep (3 seeds, 1600 halos) ===")
        seeds3 = (42, 43, 44)
        sim_cache = {}

        def eval_bns_3seed(ti, mmix, eb, tsf, sk, b_off):
            key = (float(ti), float(mmix), float(eb), float(tsf), float(sk), float(b_off))
            if key in sim_cache:
                return sim_cache[key]
            p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.0 * ((10.0 / ti) ** 1.26), "t_i": ti}
            f0s, meds, iqrs, r1s, r2s, f03s, c3s, c5s = [], [], [], [], [], [], [], []
            for sd in seeds3:
                sim = run_halo_model(
                    "mn24_2pl", p_ti, f_prompt_z0=0.0, sigma_kick_kms=sk,
                    M_mix_Msun=mmix, tau_SF_ref_Myr=tsf, eta_bns_per_cc=eb,
                    sigma_ln_y_bns=0.70, N_halo=1600, dt_Myr=0.5, seed=sd,
                    t_cc_Myr=8.0, bns_offset_Myr=b_off,
                )
                s25, s30 = sim["FeH_lt_m2p5"], sim["FeH_lt_m3p0"]
                ch = eval_halo_chi2(s25, "RPA_full")
                f0s.append(s25["f0_exact"])
                meds.append(s25["median_EuFe_all"])
                iqrs.append(s25["IQR_Eu_all"] if np.isfinite(s25["IQR_Eu_all"]) else 9.99)
                r1s.append(s25["f_rI"])
                r2s.append(s25["f_rII_0p7"])
                f03s.append(s30["f0_exact"])
                c3s.append(ch["chi2_halo_core3"])
                c5s.append(ch["chi2_halo"])
            rec = {
                "t_i_Myr": float(ti), "M_mix_Msun": float(mmix), "eta_bns": float(eb),
                "tau_SF_ref_Myr": float(tsf), "sigma_kick_kms": float(sk), "bns_offset_Myr": float(b_off),
                "f0_m2p5": float(np.mean(f0s)), "f0_m2p5_std": float(np.std(f0s)),
                "med_m2p5": float(np.mean(meds)), "IQR_m2p5": float(np.mean(iqrs)),
                "rI_m2p5": float(np.mean(r1s)), "rII_m2p5": float(np.mean(r2s)),
                "f0_m3p0": float(np.mean(f03s)),
                "chi2_halo_core3": float(np.mean(c3s)),
                "chi2_halo_core3_min": float(np.min(c3s)),
                "chi2_halo_core3_max": float(np.max(c3s)),
                "chi2_halo_all": float(np.mean(c5s)),
                "passes_95": bool(np.mean(c3s) <= PASS_CHI2_3_95),
            }
            sim_cache[key] = rec
            return rec

        # 4a. Dense 2D Causal Phase Diagram at fiducial M_mix=4e7, eta_BNS=3e-3, tau_SF=8 Gyr
        phase_2d = []
        for ti in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0]:
            for sk in [0.0, 25.0, 50.0, 80.0]:
                rec = eval_bns_3seed(ti, 4.0e7, 3.0e-3, 8000.0, sk, 8.0)
                phase_2d.append(rec)
                print(f"  Causal 2D t_i={ti:4.1f}, kick={sk:4.0f}: f0={rec['f0_m2p5']:.3f} med={rec['med_m2p5']:+6.2f} IQR={rec['IQR_m2p5']:4.2f} chi2_3={rec['chi2_halo_core3']:6.1f} [{rec['chi2_halo_core3_min']:.1f}-{rec['chi2_halo_core3_max']:.1f}] pass95={rec['passes_95']}")

        # 4b. Parameter-Space Boundary Sweep (Causal + Original-Timing Audit)
        sweep_configs = [
            ("Fiducial (M=4e7, eta=3e-3, tau=8G, kick=50)",         4e7, 3e-3,  8000.0, 50.0),
            ("Fiducial NO kicks (M=4e7, eta=3e-3, tau=8G, k=0)",    4e7, 3e-3,  8000.0,  0.0),
            ("Low M_mix (M=2e7, eta=3e-3, tau=8G, kick=50)",        2e7, 3e-3,  8000.0, 50.0),
            ("High M_mix (M=7e7, eta=3e-3, tau=8G, kick=50)",       7e7, 3e-3,  8000.0, 50.0),
            ("High M_mix NO kicks (M=7e7, eta=3e-3, tau=8G, k=0)",  7e7, 3e-3,  8000.0,  0.0),
            ("Low eta_BNS (M=4e7, eta=1e-3, tau=8G, kick=50)",      4e7, 1e-3,  8000.0, 50.0),
            ("High eta_BNS (M=4e7, eta=1e-2, tau=8G, kick=50)",     4e7, 1e-2,  8000.0, 50.0),
            ("Slow halo SF (M=4e7, eta=3e-3, tau=16G, kick=50)",    4e7, 3e-3, 16000.0, 50.0),
            ("Slow halo SF NO kicks (M=4e7, eta=3e-3, tau=16G, k=0)", 4e7, 3e-3, 16000.0, 0.0),
            ("Fast halo SF (M=4e7, eta=3e-3, tau=4G, kick=50)",     4e7, 3e-3,  4000.0, 50.0),
            ("Max-favorable (M=7e7, eta=1e-2, tau=16G, kick=50)",   7e7, 1e-2, 16000.0, 50.0),
            ("Max-favorable NO k (M=7e7, eta=1e-2, tau=16G, k=0)",  7e7, 1e-2, 16000.0,  0.0),
        ]
        boundary_sweep = {"pass_criterion_chi2_3": PASS_CHI2_3_95, "causal_bns_offset_8Myr": [], "original_timing_audit_offset_0Myr": []}
        ti_grid_causal = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0]
        ti_grid_orig = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 10.0]

        print("\n  --- Causal Boundary Sweep (bns_offset=8 Myr) ---")
        for lbl, mmix, eb, tsf, sk in sweep_configs:
            pts = []
            last_pass = None
            first_fail = None
            for ti in ti_grid_causal:
                rec = eval_bns_3seed(ti, mmix, eb, tsf, sk, 8.0)
                pts.append(rec)
                if rec["passes_95"]:
                    last_pass = rec
                elif first_fail is None:
                    first_fail = rec
                    if rec["chi2_halo_core3"] > 25.0:
                        break
            boundary_sweep["causal_bns_offset_8Myr"].append({
                "label": lbl, "M_mix_Msun": mmix, "eta_bns": eb, "tau_SF_ref_Myr": tsf, "sigma_kick_kms": sk,
                "max_passing_ti_Myr": last_pass["t_i_Myr"] if last_pass else None,
                "last_pass": last_pass, "first_fail": first_fail, "evaluated_grid": pts,
            })
            lp_txt = f"<= {last_pass['t_i_Myr']:.1f} Myr (chi2_3={last_pass['chi2_halo_core3']:.2f})" if last_pass else "NONE (<0.5 Myr)"
            ff_txt = f"fails at {first_fail['t_i_Myr']:.1f} Myr (chi2_3={first_fail['chi2_halo_core3']:.1f})" if first_fail else "all pass"
            print(f"    {lbl:54s} | PASS: {lp_txt:30s} | {ff_txt}")

        print("\n  --- Original-Timing Audit Sweep (bns_offset=0 Myr) ---")
        for lbl, mmix, eb, tsf, sk in sweep_configs[:9]:
            pts = []
            last_pass = None
            first_fail = None
            for ti in ti_grid_orig:
                rec = eval_bns_3seed(ti, mmix, eb, tsf, sk, 0.0)
                pts.append(rec)
                if rec["passes_95"]:
                    last_pass = rec
                elif first_fail is None:
                    first_fail = rec
                    if rec["chi2_halo_core3"] > 25.0:
                        break
            boundary_sweep["original_timing_audit_offset_0Myr"].append({
                "label": lbl, "M_mix_Msun": mmix, "eta_bns": eb, "tau_SF_ref_Myr": tsf, "sigma_kick_kms": sk,
                "max_passing_ti_Myr": last_pass["t_i_Myr"] if last_pass else None,
                "last_pass": last_pass, "first_fail": first_fail, "evaluated_grid": pts,
            })
            lp_txt = f"<= {last_pass['t_i_Myr']:.1f} Myr (chi2_3={last_pass['chi2_halo_core3']:.2f})" if last_pass else "NONE (<1.0 Myr)"
            ff_txt = f"fails at {first_fail['t_i_Myr']:.1f} Myr (chi2_3={first_fail['chi2_halo_core3']:.1f})" if first_fail else "all pass"
            print(f"    {lbl:54s} | PASS: {lp_txt:30s} | {ff_txt}")

        print("\n=== STEP 5: Full Stochastic Comparison of Candidate Physical Channels (Causal Timing, 3-seed mean) ===")
        channel_tests = []
        p_can = {"alpha": -1.0, "t_i": 10.0}
        p_sgrb = {"alpha": -1.83, "t_i": 184.0}
        p_mn2pl_10 = {"alpha1": dns_2pl["alpha1"], "alpha2": dns_2pl["alpha2"], "A": dns_2pl["A"], "t_i": 10.0}
        p_mn2pl_2 = {"alpha1": -1.073, "alpha2": -2.337, "A": 2500.0, "t_i": 2.0}
        p_mn2pl_1 = {"alpha1": -1.073, "alpha2": -2.337, "A": 7050.0, "t_i": 1.0}
        p_mncut_10 = {"alpha1": dns_cut["alpha1"], "tau_cut": dns_cut["tau_cut_Myr"], "A": dns_cut["A"], "t_i": 10.0}

        scenarios = [
            ("S1: Canonical t^-1 BNS-only (t_i=10, kick=50)", "single_pl", p_can, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S2: sGRB Zevin+22 BNS-only (t_i=184, kick=50)", "single_pl", p_sgrb, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S3: MN24 Cutoff BNS-only (t_i=10, kick=50)", "mn24_cut", p_mncut_10, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S4: MN24 2-PL BNS-only (t_i=10, kick=50)", "mn24_2pl", p_mn2pl_10, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S5: MN24 2-PL BNS-only (t_i=10, NO kicks)", "mn24_2pl", p_mn2pl_10, 0.0, 0.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S6a: Ultra-fast Case-BB BNS-only (t_i=2, kick=50, M=4e7)", "mn24_2pl", p_mn2pl_2, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S6b: Ultra-fast Case-BB BNS-only (t_i=1, kick=50, M=4e7)", "mn24_2pl", p_mn2pl_1, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S6c: Ultra-fast Case-BB BNS-only (t_i=2, kick=50, M=7e7)", "mn24_2pl", p_mn2pl_2, 0.0, 50.0, 7.0e7, 3e-3, 1e-2, 0),
            ("S7: MN24 2-PL (t_i=10, kick=50) + Prompt MR-SNe (f_p0=0.80)", "mn24_2pl", p_mn2pl_10, 0.80, 50.0, 1.5e7, 3e-3, 1.5e-2, 0),
            ("S8: t^-1 BNS + Prompt MR-SNe (f_p0=0.85)", "single_pl", p_can, 0.85, 50.0, 1.5e7, 3e-3, 1.5e-2, 0),
            ("S9: MN24 2-PL (t_i=10, kick=50) + Prompt Collapsars (f_p0=0.80, PL)", "mn24_2pl", p_mn2pl_10, 0.80, 50.0, 7.0e7, 3e-3, 1.8e-3, 1),
        ]
        for sname, mtype, prm, fp, sk, mmix, eb, ep, pl_pr in scenarios:
            s25_list, s30_list, ch3_list, ch5_list = [], [], [], []
            for sd in seeds3:
                sim = run_halo_model(mtype, prm, f_prompt_z0=fp, sigma_kick_kms=sk, M_mix_Msun=mmix,
                                     tau_SF_ref_Myr=8000.0, eta_bns_per_cc=eb, eta_prompt_per_cc=ep,
                                     use_powerlaw_pr=pl_pr, N_halo=1600, dt_Myr=0.5, seed=sd,
                                     t_cc_Myr=8.0, bns_offset_Myr=8.0)
                s25_list.append(sim["FeH_lt_m2p5"])
                s30_list.append(sim["FeH_lt_m3p0"])
                ch_h = eval_halo_chi2(sim["FeH_lt_m2p5"], "RPA_full")
                ch3_list.append(ch_h["chi2_halo_core3"])
                ch5_list.append(ch_h["chi2_halo"])
            s25 = {
                "f0_exact": float(np.mean([x["f0_exact"] for x in s25_list])),
                "median_EuFe_all": float(np.mean([x["median_EuFe_all"] for x in s25_list])),
                "IQR_Eu_all": float(np.mean([x["IQR_Eu_all"] if np.isfinite(x["IQR_Eu_all"]) else 9.99 for x in s25_list])),
                "f_rI": float(np.mean([x["f_rI"] for x in s25_list])),
                "f_rII_0p7": float(np.mean([x["f_rII_0p7"] for x in s25_list])),
                "mean_Nr": float(np.mean([x["mean_Nr"] for x in s25_list])),
                "mean_t_Myr": float(np.mean([x["mean_t_Myr"] for x in s25_list])),
            }
            s30 = {"f0_exact": float(np.mean([x["f0_exact"] for x in s30_list]))}
            best_d = min((eval_disk_chi2(bb16, mtype, prm, f_prompt_z0=fp, t_sun_Myr=ts) for ts in np.linspace(7500, 11500, 9)), key=lambda d: d["chi2_disk"])
            prm_dns = dict(prm, t_i_Gyr=prm["t_i"] * 1e-3)
            if "tau_cut" in prm_dns:
                prm_dns["tau_cut_Gyr"] = prm_dns["tau_cut"] * 1e-3
            ll_dns = dns_pulsar_loglike(np.array([p["tau_gw_Gyr"] for p in mn24["pulsars"]]), mtype, prm_dns, N_norm=200)
            chi2_dns = max(0.0, -2.0 * (ll_dns - (-108.767)))
            c3_m, c5_m = float(np.mean(ch3_list)), float(np.mean(ch5_list))
            row = {
                "scenario": sname, "f_prompt_z0": fp,
                "chi2_dns": float(chi2_dns), "chi2_disk": best_d["chi2_disk"],
                "chi2_halo_core3": c3_m, "chi2_halo_all": c5_m,
                "chi2_joint": float(chi2_dns + best_d["chi2_disk"] + c5_m),
                "halo_m2p5": s25, "halo_m3p0": s30, "disk_slope": best_d["slope_mod"],
            }
            channel_tests.append(row)
            print(f"  {sname:66s} | DNS={chi2_dns:4.1f} Disk={best_d['chi2_disk']:5.1f} H3={c3_m:6.1f} H5={c5_m:6.1f} (f0={s25['f0_exact']:.3f} med={s25['median_EuFe_all']:+5.2f} IQR={s25['IQR_Eu_all']:4.2f} rI={100*s25['f_rI']:4.1f}% rII={100*s25['f_rII_0p7']:4.1f}%)")

    # -----------------------------------------------------------------------
    # STEP 6a: Explicit Semi-Analytic vs Discrete Simulator Cross-Validation (Point 3)
    # -----------------------------------------------------------------------
    print("\n=== STEP 6a: Matched-Parameter Cross-Validation (Exact Mixture SA vs Legacy SA vs Discrete Simulator) ===")
    lam0_match = 3.0e-3 * (4.0e7 * 1.30e-3 * (10.0 ** (-2.7)) / 0.058)  # 5.367
    ev_mix_c50 = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, bns_offset_Myr=8.0)
    ev_mix_c0 = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=0.0, bns_offset_Myr=8.0)
    ev_mix_o50 = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, bns_offset_Myr=0.0)
    ev_leg_50 = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, use_legacy_single_epoch=True)

    cross_val = {"causal_bns_only_kick50": [], "causal_bns_only_kick0": [], "orig_timing_bns_only_kick50": [], "causal_mixed_prompt_bns": []}
    for key_cv, sk, boff, ev_m in [
        ("causal_bns_only_kick50", 50.0, 8.0, ev_mix_c50),
        ("causal_bns_only_kick0", 0.0, 8.0, ev_mix_c0),
        ("orig_timing_bns_only_kick50", 50.0, 0.0, ev_mix_o50),
    ]:
        print(f"  --- {key_cv} (M_mix=4e7, eta_BNS=3e-3 -> lam0={lam0_match:.3f}) ---")
        for ti in [1.0, 2.0, 3.0, 5.0, 10.0]:
            A_val = 388.0 * ((10.0 / ti) ** 1.26)
            p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": A_val, "t_i": ti}
            sim = run_halo_model("mn24_2pl", p_ti, f_prompt_z0=0.0, sigma_kick_kms=sk,
                                 M_mix_Msun=4.0e7, tau_SF_ref_Myr=8000.0, eta_bns_per_cc=3.0e-3,
                                 sigma_ln_y_bns=0.70, N_halo=1600, dt_Myr=0.5, seed=42,
                                 t_cc_Myr=8.0, bns_offset_Myr=boff)
            s25 = sim["FeH_lt_m2p5"]
            th = {"f_prompt_z0": 0.0, "log10_ti_Myr": np.log10(ti), "alpha1": -1.073, "alpha2": -2.337,
                  "log10_A": np.log10(A_val), "log10_lam_0": np.log10(lam0_match), "sigma_ln_y": 0.70}
            dm = ev_m(th)
            dl = ev_leg_50(th) if sk > 0 else None
            row = {
                "t_i_Myr": ti, "sim_f0": s25["f0_exact"], "sim_med": s25["median_EuFe_all"],
                "sim_iqr": s25["IQR_Eu_all"] if np.isfinite(s25["IQR_Eu_all"]) else 9.99,
                "mix_f0": dm["f0_halo_pred"], "mix_med": dm["med_halo_pred"], "mix_iqr": dm["iqr_halo_pred"],
                "mix_F_del": dm["F_delay_halo"],
                "legacy_f0": dl["f0_halo_pred"] if dl else None,
                "legacy_med": dl["med_halo_pred"] if dl else None,
                "legacy_iqr": dl["iqr_halo_pred"] if dl else None,
            }
            cross_val[key_cv].append(row)
            leg_s = f"| LEG=({dl['f0_halo_pred']:.3f}, {dl['med_halo_pred']:+.3f})" if dl else ""
            print(f"    ti={ti:4.1f}: SIM=({row['sim_f0']:.3f}, {row['sim_med']:+.3f}, {row['sim_iqr']:.2f}) | MIX=({row['mix_f0']:.3f}, {row['mix_med']:+.3f}, {row['mix_iqr']:.2f}) {leg_s}")

    # Mixed prompt+BNS cross-validation (equal typical per-event Eu yield: eta_tot=0.015, M_mix=1.5e7 -> lam_0=10.06)
    lam0_mix_pr = 0.015 * (1.5e7 * 1.30e-3 * (10.0 ** (-2.7)) / 0.058)  # 10.06
    p10 = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.4, "t_i": 10.0}
    print(f"  --- causal_mixed_prompt_bns (t_i=10 Myr, kick=50, M_mix=1.5e7, eta_tot=0.015 -> lam0={lam0_mix_pr:.2f}) ---")
    for fp in [0.0, 0.3, 0.5, 0.8, 1.0]:
        eb_m = max((1.0 - fp) * 0.015, 1e-6)
        ep_m = max(fp * 0.015, 1e-6)
        sim = run_halo_model("mn24_2pl", p10, f_prompt_z0=fp, sigma_kick_kms=50.0,
                             M_mix_Msun=1.5e7, tau_SF_ref_Myr=8000.0,
                             eta_bns_per_cc=eb_m, eta_prompt_per_cc=ep_m,
                             sigma_ln_y_bns=0.70, sigma_ln_y_pr=0.70, N_halo=1600, dt_Myr=0.5, seed=42,
                             t_cc_Myr=8.0, bns_offset_Myr=8.0)
        s25 = sim["FeH_lt_m2p5"]
        th = {"f_prompt_z0": fp, "log10_ti_Myr": 1.0, "alpha1": -1.073, "alpha2": -2.337,
              "log10_A": np.log10(388.4), "log10_lam_0": np.log10(lam0_mix_pr), "sigma_ln_y": 0.70}
        dm = ev_mix_c50(th)
        row = {
            "f_prompt_z0": fp, "sim_f0": s25["f0_exact"], "sim_med": s25["median_EuFe_all"],
            "sim_iqr": s25["IQR_Eu_all"] if np.isfinite(s25["IQR_Eu_all"]) else 9.99,
            "mix_f0": dm["f0_halo_pred"], "mix_med": dm["med_halo_pred"], "mix_iqr": dm["iqr_halo_pred"],
        }
        cross_val["causal_mixed_prompt_bns"].append(row)
        print(f"    fp={fp:.1f}: SIM=({row['sim_f0']:.3f}, {row['sim_med']:+.3f}, {row['sim_iqr']:.2f}) | MIX=({row['mix_f0']:.3f}, {row['mix_med']:+.3f}, {row['mix_iqr']:.2f})")

    # -----------------------------------------------------------------------
    # STEP 6b+c: Production 320k MCMC + Prior-vs-Posterior + 14-Case Sensitivity Suite
    # -----------------------------------------------------------------------
    print("\n=== STEP 6b: Production Joint 7-Parameter MCMC (Validated Causal Mixture, 20k/80k/320k Convergence) ===")
    ev_prod = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, tau_SF_halo_Myr=8000.0, bns_offset_Myr=8.0)
    fspec_prod = [
        ("f_prompt_z0", 0.0, 1.0, 0.85),
        ("log10_ti_Myr", 0.70, 1.70, 1.00),     # Post-SN GW delay t_i in [5, 50] Myr (total delay [13, 58] Myr)
        ("alpha1", -1.35, -0.85, -1.07),
        ("alpha2", -3.00, -1.45, -2.30),
        ("log10_A", 0.50, 3.30, 2.50),
        ("log10_lam_0", 0.10, 1.50, 1.00),      # Covers M_mix*eta from 2.8e4 to 7.1e5 Msun
        ("sigma_ln_y", 0.10, 1.50, 0.70),
    ]
    fx_std = {"t_sun_Myr": 10200.0}
    x0_prod = np.array([s[3] for s in fspec_prod])

    mcmc_conv = {}
    mc_prod = None
    for n_per, tag in [(5000, "20k"), (20000, "80k"), (80000, "320k")]:
        mc = run_adaptive_mcmc(ev_prod, fspec_prod, fx_std, x0_prod, n_chains=4, n_steps=n_per, seed=2026)
        mcmc_conv[tag] = {k: v for k, v in mc.items() if k != "samples"}
        if tag == "320k":
            mc_prod = mc
        print(f"  MCMC Causal MN24-2PL ({tag:4s}): acc={mc['acc_rate_mean']:.3f} max_Rhat={mc['max_rhat']:.4f} min_ESS={mc['min_ess']:.0f} | fp0={mc['params']['f_prompt_z0']['median']:.3f} [{mc['params']['f_prompt_z0']['q025']:.3f}, {mc['params']['f_prompt_z0']['q975']:.3f}]")

    pr_prod, der_prod = summarize_prior_and_derived(ev_prod, fspec_prod, fx_std, mc_prod, n_prior=20000, seed=9090)
    print(f"  -> Production PRIOR vs POSTERIOR (320k):")
    print(f"     f_prompt(z=0)      : PRIOR={pr_prod['f_prompt_z0']['median']:.3f} [{pr_prod['f_prompt_z0']['q025']:.3f}-{pr_prod['f_prompt_z0']['q975']:.3f}] -> POST={der_prod['f_prompt_z0']['median']:.3f} [68%: {der_prod['f_prompt_z0']['q16']:.3f}-{der_prod['f_prompt_z0']['q84']:.3f}] [95%: {der_prod['f_prompt_z0']['q025']:.3f}-{der_prod['f_prompt_z0']['q975']:.3f}]")
    print(f"     f_prompt([Fe/H]<-2.5): PRIOR={pr_prod['f_prompt_early']['median']:.3f} [{pr_prod['f_prompt_early']['q025']:.3f}-{pr_prod['f_prompt_early']['q975']:.3f}] -> POST={der_prod['f_prompt_early']['median']:.3f} [68%: {der_prod['f_prompt_early']['q16']:.3f}-{der_prod['f_prompt_early']['q84']:.3f}] [95%: {der_prod['f_prompt_early']['q025']:.3f}-{der_prod['f_prompt_early']['q975']:.3f}]")
    print(f"     F_delay_halo       : PRIOR={pr_prod['F_delay_halo']['median']:.3f} [{pr_prod['F_delay_halo']['q025']:.3f}-{pr_prod['F_delay_halo']['q975']:.3f}] -> POST={der_prod['F_delay_halo']['median']:.3f} [95%: {der_prod['F_delay_halo']['q025']:.3f}-{der_prod['F_delay_halo']['q975']:.3f}]")
    for nm, st in mc_prod["params"].items():
        print(f"     {nm:14s}: med={st['median']:.4f} [68%: {st['q16']:.4f}, {st['q84']:.4f}] [95%: {st['q025']:.4f}, {st['q975']:.4f}] Rhat={st['rhat']:.4f} ESS={st['ess']:.0f}")

    print("\n=== STEP 6c: 14-Case Sensitivity & Likelihood-Validation MCMC Suite (with Exact Priors) ===")
    sens_mcmc = []
    # (label, fam, sk, tsf, snuc, hds, ti_rng, use_sgrb, nia_d, b_off, lam_hi, flat_early, legacy)
    sens_configs = [
        ("1. Causal MN24 2-PL std onset (t_i in [5,50] Myr, kick=50)",         "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("2. Causal MN24 2-PL ultra-fast Case-BB (t_i in [1,50], kick=50)",    "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.00, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("3. Causal MN24 2-PL NO natal kicks (t_i in [5,50], kick=0)",         "mn24_2pl",  0.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("4. Causal MN24 2-PL slow halo SF (tau_SF=16 Gyr, [5,50], kick=50)",  "mn24_2pl", 50.0, 16000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("5. Causal MN24 2-PL + An+2026 GSF nuclear sys (+-0.3 dex)",          "mn24_2pl", 50.0,  8000.0, 0.3, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("6. Causal MN24 2-PL + An+2026 NLD nuclear sys (+-0.5 dex)",          "mn24_2pl", 50.0,  8000.0, 0.5, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("7. Causal MN24 2-PL vs R14 halo sample (t_i in [5,50], kick=50)",    "mn24_2pl", 50.0,  8000.0, 0.0, "R14",      (0.70, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("8. Causal MN24 Exp-Cutoff (t_i in [1,50] Myr, kick=50)",             "mn24_cut", 50.0,  8000.0, 0.0, "RPA_full", (0.00, 1.70), False, 0.0031, 8.0, 1.50, False, False),
        ("9. Causal Single-PL + Zevin+22 sGRB prior (kick=50)",                "single_pl", 50.0, 8000.0, 0.0, "RPA_full", (0.70, 2.60), True,  0.0031, 8.0, 1.50, False, False),
        ("10. Causal Field-MW disk N_Ia=0.0013 (f_Fe_CC_disk=0.41, [5,50])",   "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0013, 8.0, 1.50, False, False),
        ("11. Prior-sens: Flat U(0,1) prior on f_prompt([Fe/H]<-2.5) [5,50]",  "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.50, True,  False),
        ("12. Wider rate prior log10_lam_0 in [0.1, 1.7] (Causal [5,50])",     "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 8.0, 1.70, False, False),
        ("13a. Validated Mix SA matching ORIG timing (bns_off=0, [5,50])",     "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 0.0, 1.50, False, False),
        ("13b. Validated Mix SA matching ORIG timing (bns_off=0, [1,50])",     "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.00, 1.70), False, 0.0031, 0.0, 1.50, False, False),
        ("14. Legacy single-epoch SA audit (original model, [5,50])",          "mn24_2pl", 50.0,  8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031, 0.0, 1.20, False, True),
    ]

    for label, fam, sk, tsf, snuc, hds, ti_rng, use_sgrb, nia_d, boff, lam_hi, flat_e, leg in sens_configs:
        ev = build_joint_semianalytic_model(
            mn24, bb16, fam, use_pulsar_like=(not use_sgrb), use_sgrb_prior=use_sgrb,
            sigma_kick_kms=sk, tau_SF_halo_Myr=tsf, sigma_nuc_dex=snuc,
            halo_dataset=hds, N_Ia_disk=nia_d, bns_offset_Myr=boff,
            flat_early_prior=flat_e, use_legacy_single_epoch=leg,
        )
        fp_spec = ("f_prompt_early", 0.0, 1.0, 0.90) if flat_e else ("f_prompt_z0", 0.0, 1.0, 0.85)
        if fam == "mn24_2pl":
            fs = [fp_spec, ("log10_ti_Myr", ti_rng[0], ti_rng[1], 0.5 * (ti_rng[0] + ti_rng[1])),
                  ("alpha1", -1.35, -0.85, -1.07), ("alpha2", -3.00, -1.45, -2.30),
                  ("log10_A", 0.50, 3.30, 2.50), ("log10_lam_0", 0.10, lam_hi, 0.90), ("sigma_ln_y", 0.10, 1.50, 0.70)]
        elif fam == "mn24_cut":
            fs = [fp_spec, ("log10_ti_Myr", ti_rng[0], ti_rng[1], 0.80),
                  ("alpha1", -1.35, -0.85, -1.11), ("log10_tau_cut_Myr", 1.80, 3.30, 2.65),
                  ("log10_A", 0.30, 2.50, 1.48), ("log10_lam_0", 0.10, lam_hi, 0.90), ("sigma_ln_y", 0.10, 1.50, 0.70)]
        else:
            fs = [fp_spec, ("log10_ti_Myr", ti_rng[0], ti_rng[1], 2.20),
                  ("alpha", -2.80, -0.80, -1.83), ("log10_lam_0", 0.10, lam_hi, 0.90), ("sigma_ln_y", 0.10, 1.50, 0.70)]
        xi = np.array([s[3] for s in fs])
        n_st_s = 50000 if (fam == "single_pl" or flat_e) else 35000
        mc = run_adaptive_mcmc(ev, fs, fx_std, xi, n_chains=4, n_steps=n_st_s, seed=3030)
        pr_s, po_s = summarize_prior_and_derived(ev, fs, fx_std, mc, n_prior=20000, seed=9091)
        row = {
            "case": label, "max_rhat": mc["max_rhat"], "min_ess": mc["min_ess"],
            "prior_f_prompt_z0": pr_s["f_prompt_z0"],
            "f_prompt_z0": po_s["f_prompt_z0"],
            "prior_f_prompt_early": pr_s["f_prompt_early"],
            "f_prompt_early": po_s["f_prompt_early"],
            "prior_F_delay_halo": pr_s["F_delay_halo"],
            "F_delay_halo": po_s["F_delay_halo"],
            "t_i_Myr": po_s["t_i_Myr"],
        }
        sens_mcmc.append(row)
        print(f"  {label:66s} | Rhat={mc['max_rhat']:.4f} ESS={mc['min_ess']:5.0f} | fp0={row['f_prompt_z0']['median']:.2f} [{row['f_prompt_z0']['q025']:.2f}-{row['f_prompt_z0']['q975']:.2f}] | fpe PRIOR={row['prior_f_prompt_early']['median']:.2f} [{row['prior_f_prompt_early']['q025']:.2f}-{row['prior_f_prompt_early']['q975']:.2f}] -> POST={row['f_prompt_early']['median']:.2f} [{row['f_prompt_early']['q025']:.2f}-{row['f_prompt_early']['q975']:.2f}]")

    out = {
        "runtime_sec": float(time.time() - t0),
        "analytic_theorems": ana_res,
        "pulsar_and_disk": pd_res,
        "stochastic_convergence_and_limits": stoch_conv,
        "mn24_bns_only_phase_diagram_2d": phase_2d,
        "bns_only_boundary_parameter_sweep": boundary_sweep,
        "channel_comparison_stochastic": channel_tests,
        "semianalytic_vs_simulator_cross_validation": cross_val,
        "mcmc_convergence_MN24_std": mcmc_conv,
        "mcmc_prod_MN24_std_prior": pr_prod,
        "mcmc_prod_MN24_std_derived": der_prod,
        "sensitivity_mcmc_suite": sens_mcmc,
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {RESULTS_PATH} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
