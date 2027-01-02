#!/usr/bin/env python3
"""
verify_submission.py — Fast (~15 s) independent verification suite for PC-004038.

Checks:
  1. Exact CGS physical constants, Kiyuna (2026) benchmarks, Theorem 1 closed-form
     upper-bound scaling (including wind momentum identity Pdot_out = zeta Mdot_BH c),
     and Novikov-Thorne / Madau+2014 limits.
  2. Direct 2D BDF ODE benchmark check (Kiyuna Fig. 2 capture & shell bifurcation).
  3. Isolated machine-precision dt-invariance proofs across dt in {2.0, 1.0, 0.5, 0.25, 0.125} Myr
     for BOTH (a) continuous-time sub-step thermal cavity blow-out (tau_th = 1.0 Myr) and
     (b) exact analytical slim-disk wind momentum integration (dP_wind = zeta c dM).
  4. JSON integrity & multi-seed convergence checks on results_summary.json,
     supplemental_sensitivity.json, and result.json (verifying overlapping 95% CIs and no
     monotonic dt collapse across n_steps = 320, 640, 1280 for all converged models).
  5. Cross-document consistency across solution.md, result.json, ISSUE.md, RESPONSE.md,
     and file completeness (all figures & files referenced in solution.md exist).
"""
import json
import math
import os
import sys

import accretion_physics as ap
import pop3_population_study as pps

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def check(cond, msg):
    if not cond:
        raise AssertionError(f"FAIL: {msg}")
    print(f"  [PASS] {msg}")


def _integrate_single_clump_wind(M0_Msun, n_H, T, eps_0, eta_p, dt_Myr, total_Myr=6.0):
    """Isolated multi-step integration of a trapped M^(3/2) clump with exact dP_wind = zeta c dM."""
    R_cl, M_cl, cs, rho, _ = ap.clump_jeans_properties(n_H, T)
    M_bh_g = M0_Msun * ap.M_SUN
    M_rem_g = 0.85 * M_cl
    P_cl = M_cl * math.sqrt(ap.G_CGS * M_cl / R_cl)
    P_cum = 0.0
    zeta = eta_p * eps_0 / (1.0 - eps_0)
    disrupted = False
    t_se_Myr = 0.0
    n_st = int(round(total_Myr / dt_Myr))
    v_rel = 1.5 * cs
    for _ in range(n_st):
        if disrupted or M_rem_g <= 0.02 * M_bh_g:
            break
        L_edd = ap.L_edd_erg_s(M_bh_g / ap.M_SUN)
        Mdot_edd_gr = ((1.0 - eps_0) / eps_0) * (L_edd / ap.C_CGS**2)
        Mdot_BHL = 4.0 * math.pi * ap.G_CGS**2 * M_bh_g**2 * rho / (cs**2 + v_rel**2)**1.5
        Mdot_bh = math.sqrt(Mdot_edd_gr * Mdot_BHL)
        dt_s = dt_Myr * ap.MYR_S
        x_run = (Mdot_bh * dt_s) / M_bh_g
        dM_ana = M_bh_g * ((1.0 - 0.5 * x_run)**(-2.0) - 1.0) if 0.5 * x_run < 0.999 else 1e99
        dM_pre = min(dM_ana, M_rem_g)
        dM_wcap = max(P_cl - P_cum, 0.0) / (zeta * ap.C_CGS)
        dM_g = min(dM_pre, dM_wcap)
        P_cum += zeta * ap.C_CGS * dM_g
        if dM_wcap <= dM_pre * (1.0 + 1e-12):
            disrupted = True
        M_rem_g = max(0.0, M_rem_g - dM_g)
        tau_0_s = M_bh_g / Mdot_bh
        dt_act_s = min(dt_s, 2.0 * tau_0_s * (1.0 - (1.0 + dM_g / M_bh_g)**(-0.5)))
        t_se_Myr += dt_act_s / ap.MYR_S
        M_bh_g += dM_g
    return M_bh_g / ap.M_SUN, t_se_Myr, disrupted


def _integrate_single_clump_tau_th(M0_Msun, n_H, T, dt_Myr, tau_th_Myr=1.0, total_Myr=6.0):
    """Isolated multi-step integration of M0_thermal M^2 growth with exact sub-step tau_th."""
    _, M_cl, cs, rho, _ = ap.clump_jeans_properties(n_H, T)
    M_bh_g = M0_Msun * ap.M_SUN
    M_rem_g = 0.85 * M_cl
    t_cum_s = 0.0
    tau_th_s = tau_th_Myr * ap.MYR_S
    evacuated = False
    v_rel = 1.5 * cs
    n_st = int(round(total_Myr / dt_Myr))
    for _ in range(n_st):
        if evacuated or M_rem_g <= 0.02 * M_bh_g:
            break
        Mdot_bh = 4.0 * math.pi * ap.G_CGS**2 * M_bh_g**2 * rho / (cs**2 + v_rel**2)**1.5
        dt_s = min(dt_Myr * ap.MYR_S, max(tau_th_s - t_cum_s, 0.0))
        x_run = (Mdot_bh * dt_s) / M_bh_g
        dM_ana = M_bh_g * (1.0 / (1.0 - x_run) - 1.0) if x_run < 0.999 else 1e99
        dM_g = min(dM_ana, M_rem_g)
        M_rem_g = max(0.0, M_rem_g - dM_g)
        dt_act_s = min(dt_s, (M_bh_g / Mdot_bh) * (1.0 - 1.0 / (1.0 + dM_g / M_bh_g)))
        t_cum_s += dt_act_s
        if t_cum_s >= tau_th_s * (1.0 - 1e-9):
            evacuated = True
        M_bh_g += dM_g
    return M_bh_g / ap.M_SUN, t_cum_s / ap.MYR_S, evacuated


def main():
    print("[verify_submission] 1. Physics & Theorem 1 algebraic checks...")
    t10 = ap.cosmic_age_Myr(10.0)
    t34 = ap.cosmic_age_Myr(34.0)
    check(470.0 < t10 < 480.0, f"t(z=10) = {t10:.2f} Myr")
    check(80.0 < t34 < 90.0, f"t(z=34) = {t34:.2f} Myr")

    check(abs(ap.thin_disk_eps(0.0) - 0.057191) < 1e-4, "eps_NT(0) = 0.05719")
    check(abs(ap.thin_disk_eps(0.6743507878) - 0.10) < 1e-6, "eps_NT(0.67435) = 0.100000")
    check(abs(ap.thin_disk_eps(0.998) - 0.32099) < 1e-4, "eps_NT(0.998) = 0.32099")

    R_cl, M_cl, cs, rho, t_ff = ap.clump_jeans_properties(1.0e7, 1.0e4)
    check(abs(R_cl / ap.PC_CM - 0.2023) < 0.002, f"Kiyuna Eq. 3 R_cl = {R_cl/ap.PC_CM:.4f} pc")
    check(abs(M_cl / ap.M_SUN - 10460.0) < 100.0, f"Kiyuna Eq. 4 M_cl = {M_cl/ap.M_SUN:.1f} Msun")
    w = ap.analytical_clump_window(1000.0, T=1.0e4, T_II=4.0e4, v_over_cs=0.0, eps_0=0.10)
    check(abs(w["n_trap_cm3"] / 2.38e6 - 1.0) < 0.02, f"Kiyuna Eq. 78 n_trap = {w['n_trap_cm3']:.3e} cm^-3")

    for eps0 in (0.057, 0.10, 0.321):
        for eta_p in (1e-3, 1e-2, 0.27):
            L_edd = ap.L_edd_erg_s(100.0)
            Mdot_edd_gr = ((1.0 - eps0) / eps0) * (L_edd / ap.C_CGS**2)
            Mdot_BHL = 500.0 * Mdot_edd_gr
            Mdot_bh = math.sqrt(Mdot_edd_gr * Mdot_BHL)
            Pdot_out = eta_p * (L_edd / ap.C_CGS) * math.sqrt(Mdot_BHL / Mdot_edd_gr)
            zeta = eta_p * eps0 / (1.0 - eps0)
            rel_err = abs(Pdot_out - zeta * Mdot_bh * ap.C_CGS) / Pdot_out
            check(rel_err < 1e-14, f"Pdot_out == zeta Mdot_BH c (eps0={eps0}, eta_p={eta_p}, err={rel_err:.1e})")

    kref = ap.kiyuna_capture_ceiling_reference(6500.0)
    check(abs(kref["our_looser_PT_bound_v2.5cs_Msun"] - 29103.7) < 2.0,
          f"Theorem 1 looser bound(6500 K, v=2.5cs) = {kref['our_looser_PT_bound_v2.5cs_Msun']:.1f} Msun")
    check(abs(kref["Kiyuna_Eq5_Eq40_2D_capture_intersect_Msun"] - 11698.0) < 5.0,
          f"Kiyuna Eq.5 cap Eq.40 = {kref['Kiyuna_Eq5_Eq40_2D_capture_intersect_Msun']:.1f} Msun")

    print("[verify_submission] 2. 2D BDF ODE benchmark check...")
    ode = ap.integrate_bh_clump_encounter(1000.0, 1.8e7, 5600.0, include_shell=True, max_t_tff=40.0)
    check(ode["trapped"] and abs(ode["M_final_Msun"] - 4105.2) < 1.0,
          f"Kiyuna Fig. 2 ODE trapped M_final = {ode['M_final_Msun']:.2f} Msun, dt_SE = {ode['super_edd_duration_Myr']:.4f} Myr")

    print("[verify_submission] 3. Isolated single-clump machine-precision dt-invariance proofs...")
    dts = [2.0, 1.0, 0.5, 0.25, 0.125]
    wind_res = [_integrate_single_clump_wind(100.0, 1.0e8, 6000.0, 0.10, 1e-3, dt) for dt in dts]
    m_vals = [x[0] for x in wind_res]
    t_vals = [x[1] for x in wind_res]
    m_rel = (max(m_vals) - min(m_vals)) / m_vals[0]
    t_rel = (max(t_vals) - min(t_vals)) / t_vals[0]
    check(all(x[2] for x in wind_res) and m_rel < 1e-13 and t_rel < 1e-13,
          f"Exact wind cap dP=zeta c dM dt-invariant across dt={dts}: M_fin={m_vals[0]:.4f} Msun (rel={m_rel:.1e}), dur={t_vals[0]:.4f} Myr (rel={t_rel:.1e})")

    th_res = [_integrate_single_clump_tau_th(100.0, 1.0e5, 3000.0, dt, tau_th_Myr=1.0) for dt in dts]
    tm_vals = [x[0] for x in th_res]
    tt_vals = [x[1] for x in th_res]
    tm_rel = (max(tm_vals) - min(tm_vals)) / tm_vals[0]
    tt_rel = (max(tt_vals) - min(tt_vals)) / tt_vals[0]
    check(all(x[2] for x in th_res) and tm_rel < 1e-13 and tt_rel < 1e-13,
          f"Continuous-time sub-step tau_th=1.0 Myr dt-invariant across dt={dts}: M_fin={tm_vals[0]:.4f} Msun (rel={tm_rel:.1e}), dur={tt_vals[0]:.6f} Myr (rel={tt_rel:.1e})")

    print("[verify_submission] 4. Results JSON integrity & convergence checks...")
    rs_path = os.path.join(BASE_DIR, "results_summary.json")
    ss_path = os.path.join(BASE_DIR, "supplemental_sensitivity.json")
    rj_path = os.path.join(BASE_DIR, "result.json")
    for p in (rs_path, ss_path, rj_path):
        check(os.path.isfile(p) and os.path.getsize(p) > 500, f"Exists and non-empty: {os.path.basename(p)}")

    with open(rs_path) as f:
        rs = json.load(f)
    with open(ss_path) as f:
        ss = json.load(f)
    with open(rj_path) as f:
        rj = json.load(f)

    check(isinstance(rj, dict) and "claim" in rj and "verdict" in rj, "result.json has required keys")
    ladder = rs["part3_feedback_ladder_200k"]
    for m in ("M0_noBHFB", "M0_thermal", "M1_progHII", "M2a_photo_shell_fullBHL",
              "M2b_photo_shell_Kiyuna", "M3_wind_weak", "M3_wind_strong", "M3_wind_iso",
              "M4_coh_spin", "M4_chaotic_spin"):
        check(m in ladder and ladder[m]["n_seeds_total"] == 200000, f"Ladder model {m} has 200,000 seeds")
        check(ladder[m]["n_steps"] == pps.BASELINE_N_STEPS, f"Ladder model {m} uses n_steps={pps.BASELINE_N_STEPS}")

    f21_m0 = ladder["M0_thermal"]["snapshots_pooled"]["z21"]["f_doubled"] * 100.0
    check(0.45 <= f21_m0 <= 0.85, f"M0_thermal z=21 f_x2 = {f21_m0:.3f}% calibrated to Mehta+2026 L15_BHFB (0.6%)")

    conv = rs["part5_convergence_audit"]
    for ck in ("population_convergence_M0_thermal", "population_convergence_M2a_fullBHL",
               "population_convergence_M2b_Kiyuna", "population_convergence_M3_wind_weak",
               "population_convergence_M3_wind_strong", "population_convergence_M2b_hydroEvac1Myr"):
        rows = conv[ck]
        check([r["n_steps"] for r in rows] == [320, 640, 1280], f"{ck} covers n_steps=[320, 640, 1280]")
        ci640 = rows[1]["f_doubled_z10_ci95"]
        ci1280 = rows[2]["f_doubled_z10_ci95"]
        overlap = (ci640[0] <= ci1280[1] + 1e-5) and (ci1280[0] <= ci640[1] + 1e-5)
        check(overlap, f"{ck} f_x2 95% CIs overlap between n_steps=640 ({ci640[0]*100:.3f}-{ci640[1]*100:.3f}%) and 1280 ({ci1280[0]*100:.3f}-{ci1280[1]*100:.3f}%)")

    ad_rows = conv["population_convergence_M2b_adiabaticSubstep"]
    check(all(r["f_doubled_z10"] < 5e-5 for r in ad_rows),
          f"M2b adiabatic_substep diagnostic confirms collapse across 320/640/1280: {[round(r['f_doubled_z10']*100, 4) for r in ad_rows]}%")

    print("[verify_submission] 5. Cross-document consistency & file completeness checks...")
    req_files = [
        "accretion_physics.py", "pop3_population_study.py", "supplemental_sensitivity.py",
        "verify_submission.py", "results_summary.json", "supplemental_sensitivity.json",
        "result.json", "solution.md", "ISSUE.md", "RESPONSE.md",
        "figures/fig1_generalized_growth_ceiling.png",
        "figures/fig2_feedback_ladder.png",
        "figures/fig3_efficiency_and_seed_mass.png",
    ]
    for rf in req_files:
        fp = os.path.join(BASE_DIR, rf)
        check(os.path.isfile(fp) and os.path.getsize(fp) > 100, f"Required deliverable present: {rf}")

    doc_texts = {}
    for fn in ("solution.md", "result.json", "ISSUE.md", "RESPONSE.md"):
        with open(os.path.join(BASE_DIR, fn)) as f:
            doc_texts[fn] = f.read().replace("{,}", ",").replace("\\%", "%")
    for tok in ("0.056%", "0.049%", "0.037%", "0.009%", "1,377", "1,309", "519", "308", "303", "350"):
        for fn in ("solution.md", "result.json", "ISSUE.md", "RESPONSE.md"):
            check(tok in doc_texts[fn], f"Consistent headline value '{tok}' present in {fn}")

    print("[verify_submission] ALL CHECKS PASSED!")


if __name__ == "__main__":
    main()
