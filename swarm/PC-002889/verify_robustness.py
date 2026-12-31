#!/usr/bin/env python3
"""
Module 6: Robustness Stress Tests & Discrete-Simulator Posterior Predictive Check
for PC-002889.

Reproduces four additional validation and sensitivity checks (~5 min on <=2 CPU cores):
  A. 8-Parameter Independent Two-Rate MCMC: relaxes the single coupled rate scale
     lambda_0 by introducing independent BNS and prompt rates (log10_lam_b0,
     log10_lam_p0) inside an exact 4-branch (N_b=0/>0 x N_p=0/>0) two-channel
     compound-Poisson mixture with spectroscopic upper-limit floor [Eu/Fe] < -1.0.
  B. Massive-Star Lifetime t_cc Sensitivity: varies t_cc in {0, 5, 8, 12} Myr
     (with causal bns_offset = t_cc) in both the discrete simulator (3-seed means)
     and joint MCMC.
  C. Additional Merger-Only Boundary Checks: evaluates Maoz & Nakar's published
     shallower 2-PL parameters (alpha2 = -1.9, A(10 Myr) = 89), spectroscopic
     upper-limit floor f0_obs_floor ([Eu/Fe] < -1.0), and the 5-term halo
     criterion chi^2_halo,5 <= 11.07 (95% CL, 5 dof).
  D. Out-of-Sample Posterior Predictive Check (PPC): propagates 20 thinned draws
     from the causal production MCMC directly through the full Numba discrete
     multi-halo simulator (N_halo = 1600) to verify agreement with both the
     64-cell semi-analytic likelihood and observed Brauer+2021 / RPA DR4
     (including out-of-sample r-I and r-II fractions).
  E. Solar CCSN Iron Fraction & Distributed CCSN Lifetime Sensitivity: varies
     f_Fe_CC_halo in {0.30, 0.40, 0.50} in both the causal discrete simulator
     and joint MCMC, and tests distributed massive-star lifetimes Uniform[5, 15] Myr
     vs fixed 8 Myr in the discrete simulator.

Writes robustness_summary.json next to this script.
"""
import json
import math
import os
import sys
import time
import numpy as np
from numba import njit

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)

from analytic_theory import _pl_norm, T_MAX_MYR
from pulsar_and_disk import load_pc002889_data
from stochastic_halo_gce import run_halo_model, build_dtd_icdf_table, summarize_halo_sim
from run_pc002889 import (
    precompute_halo_cells,
    build_joint_semianalytic_model,
    run_adaptive_mcmc,
    summarize_prior_and_derived,
    eval_halo_chi2,
    PASS_CHI2_3_95,
)

OUT_PATH = os.path.join(BASE_DIR, "robustness_summary.json")


@njit(cache=True)
def _eval_two_rate_halo_numba(
    t_i, a1, a2, A, n1_norm, n2_norm,
    f_p0, lam_b0, lam_p0, sig_y, sigma_kick_kms, bns_offset_Myr, f_Fe_CC_z0, dt,
    det_floor_dex,
    w_arr, ncc_scale_arr, var_ln_fe_arr, F_pr_arr, v_esc_arr, r_g_arr,
    t_rep_arr, s_rep_arr, K_mat, gl_x, gl_w,
):
    """
    Exact 4-branch (N_b=0/>0 x N_p=0/>0) two-channel compound-Poisson mixture
    with independent BNS and prompt event rates (lam_b0, lam_p0) and smooth
    spectroscopic detection floor f0_obs = CDF(det_floor_dex).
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
            D_val = ((tau ** a1) / n1_norm + A * (tau ** a2) / n2_norm) / (1.0 + A)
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

    w10 = np.zeros(n_cells); m10 = np.zeros(n_cells); is10 = np.ones(n_cells)
    w01 = np.zeros(n_cells); m01 = np.zeros(n_cells); is01 = np.ones(n_cells)
    w11 = np.zeros(n_cells); m11 = np.zeros(n_cells); is11 = np.ones(n_cells)

    f0_exact_mix = 0.0
    F_del_mix = 0.0
    eff_mix = 0.0
    eff_pr_mix = 0.0

    for c in range(n_cells):
        wc = w_arr[c]
        fd = F_del_arr[c]
        fp = F_pr_arr[c]
        eff_b = (1.0 - f_p0) * fd
        eff_p = f_p0 * fp
        F_del_mix += wc * fd
        eff_mix += wc * (eff_b + eff_p)
        eff_pr_mix += wc * eff_p

        lb = lam_b0 * ncc_scale_arr[c] * fd if f_p0 < 0.999999 else 0.0
        lp = lam_p0 * ncc_scale_arr[c] * fp if f_p0 > 1e-6 else 0.0
        eb0 = math.exp(-lb)
        ep0 = math.exp(-lp)
        pb = 1.0 - eb0
        pp = 1.0 - ep0

        f0_exact_mix += wc * (eb0 * ep0)
        v_ex = var_obs + var_ln_fe_arr[c]

        mu_b = eff_b / f_Fe_CC_z0
        if pb > 1e-12 and mu_b > 1e-15:
            mb_d = mu_b / pb
            cv2_b = pb * (1.0 + e_sy2 / max(lb, 1e-12)) - 1.0
            if cv2_b < 1e-6:
                cv2_b = 1e-6
            vb_d = mb_d * mb_d * cv2_b
            vln_b = math.log(1.0 + cv2_b)
            w10[c] = wc * pb * ep0
            m10[c] = math.log(mb_d) - 0.5 * vln_b
            is10[c] = inv_sqrt2 / math.sqrt(vln_b + v_ex)
        else:
            mb_d = 0.0
            vb_d = 0.0

        mu_p = eff_p / f_Fe_CC_z0
        if pp > 1e-12 and mu_p > 1e-15:
            mp_d = mu_p / pp
            cv2_p = pp * (1.0 + e_sy2 / max(lp, 1e-12)) - 1.0
            if cv2_p < 1e-6:
                cv2_p = 1e-6
            vp_d = mp_d * mp_d * cv2_p
            vln_p = math.log(1.0 + cv2_p)
            w01[c] = wc * eb0 * pp
            m01[c] = math.log(mp_d) - 0.5 * vln_p
            is01[c] = inv_sqrt2 / math.sqrt(vln_p + v_ex)
        else:
            mp_d = 0.0
            vp_d = 0.0

        if pb > 1e-12 and pp > 1e-12 and (mb_d + mp_d) > 1e-15:
            m_both = mb_d + mp_d
            cv2_both = (vb_d + vp_d) / (m_both * m_both)
            if cv2_both < 1e-6:
                cv2_both = 1e-6
            vln_both = math.log(1.0 + cv2_both)
            w11[c] = wc * pb * pp
            m11[c] = math.log(m_both) - 0.5 * vln_both
            is11[c] = inv_sqrt2 / math.sqrt(vln_both + v_ex)

    fp_early_mix = eff_pr_mix / eff_mix if eff_mix > 1e-30 else f_p0

    xl_fl = det_floor_dex * ln10
    s_fl = 0.0
    for c in range(n_cells):
        if w10[c] > 0.0:
            s_fl += w10[c] * (1.0 + math.erf((xl_fl - m10[c]) * is10[c]))
        if w01[c] > 0.0:
            s_fl += w01[c] * (1.0 + math.erf((xl_fl - m01[c]) * is01[c]))
        if w11[c] > 0.0:
            s_fl += w11[c] * (1.0 + math.erf((xl_fl - m11[c]) * is11[c]))
    f0_obs = f0_exact_mix + 0.5 * s_fl

    qs = np.array([0.50, 0.25, 0.75])
    out_q = np.array([-99.0, -99.0, -99.0])
    for qi in range(3):
        q = qs[qi]
        if f0_exact_mix >= q - 1e-6:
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
                if w10[c] > 0.0:
                    s_cdf += w10[c] * (1.0 + math.erf((xl - m10[c]) * is10[c]))
                if w01[c] > 0.0:
                    s_cdf += w01[c] * (1.0 + math.erf((xl - m01[c]) * is01[c]))
                if w11[c] > 0.0:
                    s_cdf += w11[c] * (1.0 + math.erf((xl - m11[c]) * is11[c]))
            if f0_exact_mix + 0.5 * s_cdf < q:
                lo = mid
            else:
                hi = mid
        out_q[qi] = 0.5 * (lo + hi)

    q50 = out_q[0]
    iqr = (out_q[2] - out_q[1]) if (out_q[1] > -50.0 and out_q[2] > -50.0) else 9.99
    return f0_exact_mix, f0_obs, q50, iqr, F_del_mix, fp_early_mix


def main():
    t0 = time.time()
    mn24, rpa, bb16, mm = load_pc002889_data()
    halo_arrs_8 = precompute_halo_cells(8000.0, t_cc_Myr=8.0, t_prompt_Myr=10.0)
    ev_base_ref = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, bns_offset_Myr=8.0)

    # --- A. 8-Parameter Independent Two-Rate Validation & MCMC ---
    print("=== A. 8-Parameter Independent Two-Rate Exact Mixture Validation & MCMC ===")
    p10 = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.4, "t_i": 10.0}
    n1_10 = _pl_norm(-1.073, 10.0, T_MAX_MYR)
    n2_10 = _pl_norm(-2.337, 10.0, T_MAX_MYR)
    ncc_15 = 1.5e7 * 1.30e-3 * (10.0 ** (-2.7)) / 0.058
    lb_s7, lp_s7 = 3.0e-3 * ncc_15, 1.5e-2 * ncc_15

    two_rate_val = []
    for fp in [0.0, 0.05, 0.30, 0.80, 1.0]:
        s25 = run_halo_model("mn24_2pl", p10, f_prompt_z0=fp, sigma_kick_kms=50.0, M_mix_Msun=1.5e7,
                             tau_SF_ref_Myr=8000.0, eta_bns_per_cc=3e-3, eta_prompt_per_cc=1.5e-2,
                             N_halo=1600, dt_Myr=0.5, seed=42, t_cc_Myr=8.0, bns_offset_Myr=8.0)["FeH_lt_m2p5"]
        _, f0o, med2, iqr2, _, _ = _eval_two_rate_halo_numba(
            10.0, -1.073, -2.337, 388.4, n1_10, n2_10, fp, lb_s7, lp_s7, 0.70, 50.0, 8.0, 0.40,
            halo_arrs_8[11], -1.0, *halo_arrs_8[:11],
        )
        two_rate_val.append({
            "f_prompt_z0": fp, "sim_f0_floor": s25["f0_obs_floor"], "sim_med": s25["median_EuFe_all"],
            "sim_iqr": s25["IQR_Eu_all"] if np.isfinite(s25["IQR_Eu_all"]) else 9.99,
            "two_rate_f0_obs": float(f0o), "two_rate_med": float(med2), "two_rate_iqr": float(iqr2),
        })
        print(f"  val fp={fp:.2f}: SIM=({s25['f0_obs_floor']:.3f}, {s25['median_EuFe_all']:+.3f}) | 2RATE=({f0o:.3f}, {med2:+.3f})")

    def ev8(th):
        th_d = dict(th, log10_lam_0=th["log10_lam_b0"])
        base = ev_base_ref(th_d)
        t_i = 10.0 ** th["log10_ti_Myr"]
        a1, a2, A = th["alpha1"], th["alpha2"], 10.0 ** th["log10_A"]
        n1_m = _pl_norm(a1, t_i, T_MAX_MYR)
        n2_m = _pl_norm(a2, t_i, T_MAX_MYR)
        _, f0o, med_r, iqr_r, F_del, fpe = _eval_two_rate_halo_numba(
            t_i, a1, a2, A, n1_m, n2_m,
            th["f_prompt_z0"], 10.0 ** th["log10_lam_b0"], 10.0 ** th["log10_lam_p0"],
            th["sigma_ln_y"], 50.0, 8.0, 0.40, halo_arrs_8[11], -1.0, *halo_arrs_8[:11],
        )
        med_c = max(float(med_r), -2.5)
        iqr_c = float(iqr_r) if (np.isfinite(iqr_r) and iqr_r < 9.0) else 3.0
        chi2_med = ((med_c - 0.30) / 0.10) ** 2
        chi2_iqr = ((iqr_c - 0.50) / (0.15 if iqr_c >= 0.50 else 0.10)) ** 2
        chi2_f0 = (((f0o - 0.04) / 0.10) ** 2) if f0o > 0.04 else 0.0
        return {
            "chi2_tot": base["chi2_dns"] + base["chi2_disk"] + chi2_med + chi2_iqr + chi2_f0,
            "f_prompt_z0": th["f_prompt_z0"], "f_prompt_early": float(fpe), "F_delay_halo": float(F_del),
        }

    two_rate_mcmc = []
    for lbl, ti_rng in [("8-param independent two-rate [5, 50] Myr", (0.70, 1.70)),
                        ("8-param independent two-rate [1, 50] Myr", (0.00, 1.70))]:
        fs8 = [
            ("f_prompt_z0", 0.0, 1.0, 0.85), ("log10_ti_Myr", ti_rng[0], ti_rng[1], 0.5 * (ti_rng[0] + ti_rng[1])),
            ("alpha1", -1.35, -0.85, -1.07), ("alpha2", -3.00, -1.45, -2.30),
            ("log10_A", 0.50, 3.30, 2.50), ("log10_lam_b0", 0.10, 1.50, 0.75),
            ("log10_lam_p0", 0.10, 1.50, 1.10), ("sigma_ln_y", 0.10, 1.50, 0.70),
        ]
        mc8 = run_adaptive_mcmc(ev8, fs8, {"t_sun_Myr": 10200.0}, np.array([s[3] for s in fs8]), n_chains=4, n_steps=30000, seed=4040)
        pr8, po8 = summarize_prior_and_derived(ev8, fs8, {"t_sun_Myr": 10200.0}, mc8, n_prior=15000, seed=9191)
        row = {"case": lbl, "max_rhat": mc8["max_rhat"], "min_ess": mc8["min_ess"],
               "prior_f_prompt_z0": pr8["f_prompt_z0"], "f_prompt_z0": po8["f_prompt_z0"],
               "prior_f_prompt_early": pr8["f_prompt_early"], "f_prompt_early": po8["f_prompt_early"]}
        two_rate_mcmc.append(row)
        print(f"  {lbl}: Rhat={mc8['max_rhat']:.4f} ESS={mc8['min_ess']:.0f} | fp0={po8['f_prompt_z0']['median']:.3f} [{po8['f_prompt_z0']['q025']:.3f}-{po8['f_prompt_z0']['q975']:.3f}] | fpe={po8['f_prompt_early']['median']:.3f} [{po8['f_prompt_early']['q025']:.3f}-{po8['f_prompt_early']['q975']:.3f}]")

    # --- B. Massive-Star Lifetime t_cc Sensitivity ---
    print("\n=== B. Massive-Star Lifetime t_cc Sensitivity (0, 5, 8, 12 Myr) ===")
    tcc_sim = []
    for tcc in [0.0, 5.0, 8.0, 12.0]:
        entry = {"t_cc_Myr": tcc, "chi2_3_by_ti": {}}
        for ti in [1.0, 1.5, 2.0, 3.0, 10.0]:
            p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.0 * ((10.0 / ti) ** 1.26), "t_i": ti}
            c3s = [eval_halo_chi2(
                run_halo_model("mn24_2pl", p_ti, f_prompt_z0=0.0, sigma_kick_kms=50.0, M_mix_Msun=4e7,
                               tau_SF_ref_Myr=8000.0, eta_bns_per_cc=3e-3, N_halo=1600, dt_Myr=0.5,
                               seed=sd, t_cc_Myr=tcc, bns_offset_Myr=tcc)["FeH_lt_m2p5"], "RPA_full"
            )["chi2_halo_core3"] for sd in (42, 43, 44)]
            entry["chi2_3_by_ti"][str(ti)] = float(np.mean(c3s))
        tcc_sim.append(entry)
        print(f"  sim t_cc={tcc:4.1f} Myr: {entry['chi2_3_by_ti']}")

    tcc_mcmc = []
    for tcc in [5.0, 8.0, 12.0]:
        ev_t = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, t_cc_Myr=tcc, bns_offset_Myr=tcc)
        fs_t = [("f_prompt_z0", 0.0, 1.0, 0.85), ("log10_ti_Myr", 0.70, 1.70, 1.00),
                ("alpha1", -1.35, -0.85, -1.07), ("alpha2", -3.00, -1.45, -2.30),
                ("log10_A", 0.50, 3.30, 2.50), ("log10_lam_0", 0.10, 1.50, 1.00), ("sigma_ln_y", 0.10, 1.50, 0.70)]
        mc_t = run_adaptive_mcmc(ev_t, fs_t, {"t_sun_Myr": 10200.0}, np.array([s[3] for s in fs_t]), n_chains=4, n_steps=25000, seed=5050)
        pr_t, po_t = summarize_prior_and_derived(ev_t, fs_t, {"t_sun_Myr": 10200.0}, mc_t, n_prior=15000, seed=9292)
        tcc_mcmc.append({
            "t_cc_Myr": tcc, "max_rhat": mc_t["max_rhat"], "min_ess": mc_t["min_ess"],
            "f_prompt_z0": po_t["f_prompt_z0"],
            "prior_f_prompt_early": pr_t["f_prompt_early"], "f_prompt_early": po_t["f_prompt_early"],
        })
        print(f"  mcmc t_cc={tcc:4.1f} Myr: Rhat={mc_t['max_rhat']:.4f} | fp0={po_t['f_prompt_z0']['median']:.3f} [{po_t['f_prompt_z0']['q025']:.3f}-{po_t['f_prompt_z0']['q975']:.3f}] | fpe={po_t['f_prompt_early']['median']:.3f} [{po_t['f_prompt_early']['q025']:.3f}-{po_t['f_prompt_early']['q975']:.3f}]")

    # --- C. Extra Boundary Checks (MN24 published a2=-1.9, f0_obs_floor, 5-term chi2_5) ---
    print("\n=== C. Extra Boundary Checks (MN24 published a2=-1.9, f0_obs_floor, chi2_5) ===")
    mn24_pub_checks = []
    for lbl, mmix, eb, tsf, sk in [
        ("MN24 pub (a2=-1.9, A10=89) Fiducial k=50", 4e7, 3e-3, 8000.0, 50.0),
        ("MN24 pub (a2=-1.9, A10=89) High M=7e7 k=50", 7e7, 3e-3, 8000.0, 50.0),
        ("MN24 pub (a2=-1.9, A10=89) Max-fav k=0", 7e7, 1e-2, 16000.0, 0.0),
    ]:
        last_p, first_f = None, None
        for ti in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
            p_pub = {"alpha1": -1.1, "alpha2": -1.9, "A": 89.0 * ((10.0 / ti) ** 0.8), "t_i": ti}
            c3s, c5s = [], []
            for sd in (42, 43, 44):
                s25 = run_halo_model("mn24_2pl", p_pub, f_prompt_z0=0.0, sigma_kick_kms=sk, M_mix_Msun=mmix,
                                     tau_SF_ref_Myr=tsf, eta_bns_per_cc=eb, N_halo=1600, dt_Myr=0.5,
                                     seed=sd, t_cc_Myr=8.0, bns_offset_Myr=8.0)["FeH_lt_m2p5"]
                ch = eval_halo_chi2(s25, "RPA_full")
                c3s.append(ch["chi2_halo_core3"]); c5s.append(ch["chi2_halo"])
            rec = {"t_i_Myr": ti, "chi2_3": float(np.mean(c3s)), "chi2_5": float(np.mean(c5s))}
            if rec["chi2_3"] <= PASS_CHI2_3_95:
                last_p = rec
            else:
                first_f = rec
                break
        mn24_pub_checks.append({"label": lbl, "last_pass": last_p, "first_fail": first_f})
        print(f"  {lbl}: pass<={last_p['t_i_Myr'] if last_p else None} Myr, fail@{first_f['t_i_Myr']} Myr (c3={first_f['chi2_3']:.1f})")

    floor_chi5_checks = []
    for lbl, mmix, eb, tsf, sk, tis in [
        ("Live MLE Fiducial k=50", 4e7, 3e-3, 8000.0, 50.0, [0.5, 1.0, 1.5]),
        ("Live MLE High M=7e7 k=50", 7e7, 3e-3, 8000.0, 50.0, [1.0, 2.0, 3.0]),
        ("Live MLE Max-fav k=50", 7e7, 1e-2, 16000.0, 50.0, [3.0, 4.0, 5.0]),
    ]:
        for ti in tis:
            p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.0 * ((10.0 / ti) ** 1.26), "t_i": ti}
            s25 = run_halo_model("mn24_2pl", p_ti, f_prompt_z0=0.0, sigma_kick_kms=sk, M_mix_Msun=mmix,
                                 tau_SF_ref_Myr=tsf, eta_bns_per_cc=eb, N_halo=1600, dt_Myr=0.5,
                                 seed=42, t_cc_Myr=8.0, bns_offset_Myr=8.0)["FeH_lt_m2p5"]
            ch = eval_halo_chi2(s25, "RPA_full")
            c3_fl = ch["chi2_med"] + ch["chi2_iqr"] + ((((s25["f0_obs_floor"] - 0.04) / 0.10) ** 2) if s25["f0_obs_floor"] > 0.04 else 0.0)
            floor_chi5_checks.append({
                "label": lbl, "t_i_Myr": ti, "f0_exact": s25["f0_exact"], "f0_obs_floor": s25["f0_obs_floor"],
                "chi2_3_exact": ch["chi2_halo_core3"], "chi2_3_floor": float(c3_fl), "chi2_5": ch["chi2_halo"],
                "passes_chi2_5_95": bool(ch["chi2_halo"] <= 11.07),
            })

    # --- D. 20-Draw Posterior Predictive Check in Full Discrete Simulator ---
    print("\n=== D. 20-Draw Out-of-Sample Posterior Predictive Check (Discrete Simulator) ===")
    fs_p = [("f_prompt_z0", 0.0, 1.0, 0.85), ("log10_ti_Myr", 0.70, 1.70, 1.00),
            ("alpha1", -1.35, -0.85, -1.07), ("alpha2", -3.00, -1.45, -2.30),
            ("log10_A", 0.50, 3.30, 2.50), ("log10_lam_0", 0.10, 1.50, 1.00), ("sigma_ln_y", 0.10, 1.50, 0.70)]
    mc_p = run_adaptive_mcmc(ev_base_ref, fs_p, {"t_sun_Myr": 10200.0}, np.array([s[3] for s in fs_p]), n_chains=4, n_steps=15000, seed=2026)
    rng_ppc = np.random.default_rng(777)
    idx_ppc = rng_ppc.choice(len(mc_p["samples"]), size=20, replace=False)

    sim_f0s, sim_meds, sim_iqrs, sim_r1s, sim_r2s = [], [], [], [], []
    sa_f0s, sa_meds, sa_iqrs = [], [], []
    for k, idx in enumerate(idx_ppc):
        th = {s[0]: float(v) for s, v in zip(fs_p, mc_p["samples"][idx])}
        d_sa = ev_base_ref(th)
        sa_f0s.append(d_sa["f0_halo_pred"]); sa_meds.append(d_sa["med_halo_pred"]); sa_iqrs.append(d_sa["iqr_halo_pred"])
        lam_0 = 10.0 ** th["log10_lam_0"]
        mmix_ppc = 2.5e7
        ncc_ppc = mmix_ppc * 1.30e-3 * (10.0 ** (-2.7)) / 0.058
        eta_tot = lam_0 / ncc_ppc
        fp0 = th["f_prompt_z0"]
        p_d = {"alpha1": th["alpha1"], "alpha2": th["alpha2"], "A": 10.0 ** th["log10_A"], "t_i": 10.0 ** th["log10_ti_Myr"]}
        s25 = run_halo_model("mn24_2pl", p_d, f_prompt_z0=fp0, sigma_kick_kms=50.0, M_mix_Msun=mmix_ppc,
                             tau_SF_ref_Myr=8000.0, eta_bns_per_cc=max((1.0 - fp0) * eta_tot, 1e-6),
                             eta_prompt_per_cc=max(fp0 * eta_tot, 1e-6),
                             sigma_ln_y_bns=th["sigma_ln_y"], sigma_ln_y_pr=th["sigma_ln_y"],
                             N_halo=1600, dt_Myr=0.5, seed=1000 + k, t_cc_Myr=8.0, bns_offset_Myr=8.0)["FeH_lt_m2p5"]
        sim_f0s.append(s25["f0_exact"]); sim_meds.append(s25["median_EuFe_all"])
        sim_iqrs.append(s25["IQR_Eu_all"]); sim_r1s.append(s25["f_rI"]); sim_r2s.append(s25["f_rII_0p7"])

    ppc_res = {
        "n_draws": 20,
        "f0": {"sim_med": float(np.median(sim_f0s)), "sim_q16": float(np.percentile(sim_f0s, 16)),
               "sim_q84": float(np.percentile(sim_f0s, 84)), "sa_med": float(np.median(sa_f0s)),
               "max_abs_diff": float(np.max(np.abs(np.array(sim_f0s) - np.array(sa_f0s))))},
        "med_EuFe": {"sim_med": float(np.median(sim_meds)), "sim_q16": float(np.percentile(sim_meds, 16)),
                     "sim_q84": float(np.percentile(sim_meds, 84)), "sa_med": float(np.median(sa_meds)),
                     "max_abs_diff": float(np.max(np.abs(np.array(sim_meds) - np.array(sa_meds))))},
        "IQR_Eu": {"sim_med": float(np.median(sim_iqrs)), "sim_q16": float(np.percentile(sim_iqrs, 16)),
                   "sim_q84": float(np.percentile(sim_iqrs, 84)), "sa_med": float(np.median(sa_iqrs)),
                   "max_abs_diff": float(np.max(np.abs(np.array(sim_iqrs) - np.array(sa_iqrs))))},
        "rI_out_of_sample": {"sim_med": float(np.median(sim_r1s)), "sim_q16": float(np.percentile(sim_r1s, 16)),
                             "sim_q84": float(np.percentile(sim_r1s, 84))},
        "rII_out_of_sample": {"sim_med": float(np.median(sim_r2s)), "sim_q16": float(np.percentile(sim_r2s, 16)),
                              "sim_q84": float(np.percentile(sim_r2s, 84))},
    }
    print(f"  PPC f0={ppc_res['f0']['sim_med']:.3f} (SA {ppc_res['f0']['sa_med']:.3f}, max|d|={ppc_res['f0']['max_abs_diff']:.3f})")
    print(f"  PPC med={ppc_res['med_EuFe']['sim_med']:+.3f} (SA {ppc_res['med_EuFe']['sa_med']:+.3f}, max|d|={ppc_res['med_EuFe']['max_abs_diff']:.3f})")
    print(f"  PPC IQR={ppc_res['IQR_Eu']['sim_med']:.3f} (SA {ppc_res['IQR_Eu']['sa_med']:.3f}, max|d|={ppc_res['IQR_Eu']['max_abs_diff']:.3f})")
    print(f"  PPC out-of-sample r-I={100*ppc_res['rI_out_of_sample']['sim_med']:.1f}% (obs 36.7%), r-II={100*ppc_res['rII_out_of_sample']['sim_med']:.1f}% (obs 6.7%)")

    # --- E. f_Fe_CC_halo Sensitivity ({0.30, 0.40, 0.50}) & Distributed CCSN Lifetimes ---
    print("\n=== E. f_Fe_CC_halo Sensitivity ({0.30, 0.40, 0.50}) & Distributed CCSN Lifetimes ===")
    ffecc_sim = []
    for fcc in [0.30, 0.40, 0.50]:
        entry = {"f_Fe_CC": fcc, "chi2_3_by_ti": {}}
        for ti in [0.5, 1.0, 1.5, 2.0, 3.0, 10.0]:
            p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.0 * ((10.0 / ti) ** 1.26), "t_i": ti}
            c3s = [eval_halo_chi2(
                run_halo_model("mn24_2pl", p_ti, f_prompt_z0=0.0, sigma_kick_kms=50.0, M_mix_Msun=4e7,
                               tau_SF_ref_Myr=8000.0, f_Fe_CC_z0=fcc, eta_bns_per_cc=3e-3, N_halo=1600,
                               dt_Myr=0.5, seed=sd, t_cc_Myr=8.0, bns_offset_Myr=8.0)["FeH_lt_m2p5"], "RPA_full"
            )["chi2_halo_core3"] for sd in (42, 43, 44)]
            entry["chi2_3_by_ti"][str(ti)] = float(np.mean(c3s))
        ffecc_sim.append(entry)
        print(f"  sim f_Fe_CC={fcc:.2f}: {entry['chi2_3_by_ti']}")

    ffecc_mcmc = []
    for fcc in [0.30, 0.40, 0.50]:
        ev_f = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, f_Fe_CC_halo=fcc, bns_offset_Myr=8.0)
        mc_f = run_adaptive_mcmc(ev_f, fs_p, {"t_sun_Myr": 10200.0}, np.array([s[3] for s in fs_p]), n_chains=4, n_steps=25000, seed=6060)
        pr_f, po_f = summarize_prior_and_derived(ev_f, fs_p, {"t_sun_Myr": 10200.0}, mc_f, n_prior=15000, seed=9393)
        ffecc_mcmc.append({
            "f_Fe_CC": fcc, "max_rhat": mc_f["max_rhat"], "min_ess": mc_f["min_ess"],
            "f_prompt_z0": po_f["f_prompt_z0"],
            "prior_f_prompt_early": pr_f["f_prompt_early"], "f_prompt_early": po_f["f_prompt_early"],
        })
        print(f"  mcmc f_Fe_CC={fcc:.2f}: Rhat={mc_f['max_rhat']:.4f} | fp0={po_f['f_prompt_z0']['median']:.3f} [{po_f['f_prompt_z0']['q025']:.3f}-{po_f['f_prompt_z0']['q975']:.3f}] | fpe={po_f['f_prompt_early']['median']:.3f} [{po_f['f_prompt_early']['q025']:.3f}-{po_f['f_prompt_early']['q975']:.3f}]")

    @njit
    def _sim_dist_tcc(N_halo, M_mix, sk, tau_grid, cdf_grid, seed):
        np.random.seed(seed)
        dt = 0.5; n_steps = int(1200.0 / dt)
        Z_Fe_sun = 1.30e-3; Eu_Fe_sun = 2.846e-4; y_Fe_CC = 0.058; N_CC = 0.010; y_Fe_Ia = 0.70; N_Ia = 0.0031; W = 8.0
        y_Eu_b = ((y_Fe_CC / 0.40) * Eu_Fe_sun) / 3.0e-3
        mu_b = -0.5 * 0.70 * 0.70
        ia_norm = (13000.0 ** (-0.1) - 40.0 ** (-0.1)) / (-0.1)
        max_out = N_halo * 300
        out_feh = np.empty(max_out); out_eu = np.empty(max_out); out_w = np.empty(max_out)
        out_nr = np.empty(max_out, dtype=np.int32); out_t = np.empty(max_out); idx = 0
        fe_q = np.zeros(n_steps); eu_q = np.zeros(n_steps); nr_q = np.zeros(n_steps, dtype=np.int32)
        for _ in range(N_halo):
            M_gal = (np.sqrt(1e5) + np.random.random() * (np.sqrt(1e9) - np.sqrt(1e5))) ** 2
            m7 = M_gal / 1e7; tau_SF = 8000.0 * (m7 ** (-0.3))
            v_esc = 35.0 * (m7 ** 0.22); r_g = 0.50 * (m7 ** 0.25)
            M_gas0 = max(min(M_mix, 10.0 * M_gal), 5e4)
            t_q = min(1200.0, 450.0 * (m7 ** 0.20))
            fe_q[:] = 0.0; eu_q[:] = 0.0; nr_q[:] = 0
            mg = M_gas0; mfe = M_gas0 * Z_Fe_sun * (10.0 ** (-4.5)); meu = 0.0; cnr = 0
            for s in range(n_steps):
                t = (s + 0.5) * dt
                if t > t_q or mg <= 0.05 * M_gas0: break
                mfe += fe_q[s]; meu += eu_q[s]; cnr += nr_q[s]
                feh = np.log10(max((mfe / mg) / Z_Fe_sun, 1e-12))
                dm = (mg / tau_SF) * (1.0 - np.exp(-t / 30.0)) * dt
                if -4.2 <= feh <= -1.5 and dm > 0.0 and idx < max_out:
                    out_feh[idx] = feh
                    out_eu[idx] = np.log10((meu / mfe) / Eu_Fe_sun) if meu > 0 else -99.0
                    out_w[idx] = dm; out_nr[idx] = cnr; out_t[idx] = t; idx += 1
                if feh > -1.4: break
                n_cc = np.random.poisson(N_CC * dm)
                if n_cc > 0:
                    if n_cc <= 15:
                        for _ in range(n_cc):
                            sd = s + int(round((5.0 + 10.0 * np.random.random()) / dt))
                            if sd < n_steps: fe_q[sd] += y_Fe_CC * np.exp(-0.06125 + 0.35 * np.random.standard_normal())
                    else:
                        tot_fe = n_cc * y_Fe_CC * (1.0 + 0.35 * np.random.standard_normal() / np.sqrt(float(n_cc)))
                        for b in range(5):
                            sd = s + int(round((6.0 + 2.0 * b) / dt))
                            if sd < n_steps: fe_q[sd] += 0.2 * max(tot_fe, 0.0)
                    n_ia = np.random.poisson((N_Ia / N_CC) * n_cc)
                    for _ in range(n_ia):
                        tau_ia = (40.0 ** (-0.1) + np.random.random() * (-0.1) * ia_norm) ** (-10.0)
                        sd = s + int(round(tau_ia / dt))
                        if sd < n_steps: fe_q[sd] += y_Fe_Ia
                    n_b = np.random.poisson(3.0e-3 * n_cc)
                    for _ in range(n_b):
                        u = np.random.random()
                        lo = 0; hi = cdf_grid.shape[0] - 1
                        while lo + 1 < hi:
                            mid = (lo + hi) >> 1
                            if cdf_grid[mid] <= u: lo = mid
                            else: hi = mid
                        dc = cdf_grid[hi] - cdf_grid[lo]
                        tau_d = tau_grid[lo] + ((u - cdf_grid[lo]) / dc if dc > 1e-15 else 0.0) * (tau_grid[hi] - tau_grid[lo])
                        sd = s + int(round((5.0 + 10.0 * np.random.random() + tau_d) / dt))
                        if sd < n_steps:
                            ret = True
                            if sk > 1e-9:
                                vx = sk * np.random.standard_normal(); vy = sk * np.random.standard_normal(); vz = sk * np.random.standard_normal()
                                vk = np.sqrt(vx * vx + vy * vy + vz * vz)
                                if vk > v_esc and vk > (r_g * 977.792) / max(tau_d, 1e-4): ret = False
                            if ret:
                                eu_q[sd] += y_Eu_b * np.exp(mu_b + 0.70 * np.random.standard_normal())
                                nr_q[sd] += 1
                fr = min((1.0 + W) * (dm / max(mg, 1.0)), 0.5)
                mg *= (1.0 - fr); mfe *= (1.0 - fr); meu *= (1.0 - fr)
        return out_feh[:idx], out_eu[:idx], out_w[:idx], out_nr[:idx], out_t[:idx]

    dist_tcc_res = []
    for ti in [0.5, 1.0, 1.5, 2.0, 3.0, 10.0]:
        p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.0 * ((10.0 / ti) ** 1.26), "t_i": ti}
        tg, cg = build_dtd_icdf_table("mn24_2pl", p_ti)
        c3s, f0s, meds = [], [], []
        for sd in (42, 43, 44):
            fe, eu, ww, nn, tt = _sim_dist_tcc(1600, 4e7, 50.0, tg, cg, sd)
            s = summarize_halo_sim(fe, eu, ww, nn, tt, feh_max=-2.5, seed=sd + 100)
            c3s.append(eval_halo_chi2(s, "RPA_full")["chi2_halo_core3"])
            f0s.append(s["f0_exact"]); meds.append(s["median_EuFe_all"])
        dist_tcc_res.append({"t_i_Myr": ti, "f0": float(np.mean(f0s)), "med": float(np.mean(meds)), "chi2_3": float(np.mean(c3s))})
        print(f"  dist_tcc [5,15] ti={ti:4.1f}: f0={np.mean(f0s):.3f} med={np.mean(meds):+6.2f} chi2_3={np.mean(c3s):6.1f}")

    out = {
        "runtime_sec": float(time.time() - t0),
        "two_rate_validation": two_rate_val,
        "two_rate_mcmc_8param": two_rate_mcmc,
        "t_cc_simulator_sensitivity": tcc_sim,
        "t_cc_mcmc_sensitivity": tcc_mcmc,
        "mn24_published_alpha2_m1p9_boundary": mn24_pub_checks,
        "f0_floor_and_chi2_5_checks": floor_chi5_checks,
        "posterior_predictive_check_20draws": ppc_res,
        "f_Fe_CC_simulator_sensitivity": ffecc_sim,
        "f_Fe_CC_mcmc_sensitivity": ffecc_mcmc,
        "distributed_t_cc_5_15Myr_simulator": dist_tcc_res,
    }
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {OUT_PATH} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
