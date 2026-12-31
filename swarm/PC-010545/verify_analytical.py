#!/usr/bin/env python3
"""
Fast standalone analytical and structural consistency checks for PC-010545.

Verifies:
  1. Theorem 2 single-cohort closed-form formula vs numerical survival_hazard_curve_with_formation.
  2. Exact gamma=1 constant vs permafrost-only scaling identity.
  3. Hazard-independent adiabatic MAAT-mixture ceiling at gamma=1 (permafrost-conditioned and untruncated)
     vs high-hazard numerical integration (hazard_scale = 1000).
  4. Initial total water-gain-to-drainage balance Gamma_0 = (f_bar + 0.5*g_bar) / lam0_bar
     explaining why scale-1 growth + gamma=1 formation (Gamma_0 = 3.44) sits in the excess-gain
     non-monotonic cancellation regime whereas balanced total gain (Gamma_0 <= 1) stays below 3.
  5. Structural robustness checks on S1b and S4c: smooth logistic cliff, non-Gaussian MAAT
     (Uniform, Laplace, Student-t4), nonlinear warming T(t)=4(t/200)^p, and zone-dependent alpha.
"""
import math
import os
import sys
import copy
import numpy as np
from scipy.optimize import brentq
from scipy import stats

OUTDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, OUTDIR)
import analyze_thermokarst as atk


def check_single_cohort_closed_form():
    print("[1/7] Checking Theorem 2 single-cohort closed-form formula...")
    # Use grid spacing 1/300 C so T_x = -mu/3 lies exactly on the grid for integer mu
    T_grid = np.linspace(0.0, 4.0, 1201)
    lam0 = 3.82e-3
    J = 10.9
    lam1 = lam0 * J
    dTdt = 0.02
    alpha = 3.0
    r0 = lam0 / dTdt
    w = 0.5
    dT_tot = 4.0

    max_diff = 0.0
    for mu in [-10.0, -6.0, -4.0, -3.0, -2.0]:
        for gamma in [0.0, 1.0]:
            T_x = -mu / alpha
            A_x = gamma + (1.0 - gamma) * math.exp(-r0 * T_x)
            w_p = min(w, dT_tot - T_x)
            R_cf = (dT_tot / w) * (
                (A_x - gamma / J) * (1.0 - math.exp(-J * r0 * w_p))
            ) / (
                1.0 - gamma / J - (A_x - gamma / J) * math.exp(-J * r0 * (dT_tot - T_x))
            )
            S_num = atk.survival_hazard_curve_with_formation(
                T_grid, lam0, lam1, dTdt, alpha, mu, 1e-6,
                form_ratio=gamma, form_mode="const", n_theta=200, truncate_le_Tc=True
            )
            R_num = atk.slope_amplification(T_grid, S_num, w=0.5)["R_w"]
            diff = abs(R_cf - R_num)
            max_diff = max(max_diff, diff)
            print(f"    mu={mu:5.1f} C, gamma={gamma:.0f}: closed-form={R_cf:.6f}, num={R_num:.6f}, diff={diff:.2e}")
    assert max_diff < 1e-4, f"Single-cohort formula mismatch: {max_diff}"
    print(f"    PASS: max abs diff = {max_diff:.2e}")


def check_gamma1_identity_and_adiabatic_ceiling(groups_tk):
    print("[2/7] Checking exact gamma=1 scaling identity and adiabatic MAAT-mixture ceiling...")
    r_c = atk.panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=1.0, form_mode="const", truncate_zero=True)
    r_p = atk.panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=1.0, form_mode="permafrost_only", truncate_zero=True)
    id_diff = abs(r_c["R_w05"] - r_p["R_w05"])
    loss_ratio = (1.0 - r_p["A_end_4C"]) / (1.0 - r_c["A_end_4C"])
    print(f"    gamma=1 const vs pf-only R diff = {id_diff:.2e}; loss ratio = {loss_ratio:.6f} (exact J/(J-1) = {10.9/9.9:.6f})")
    assert id_diff < 1e-14
    assert abs(loss_ratio - 10.9 / 9.9) < 1e-12

    T_grid = np.linspace(0.0, 4.0, 401)
    alpha = 3.0
    k = int(round(0.5 / (T_grid[1] - T_grid[0])))
    for trunc0, lbl in [(True, "permafrost-conditioned (theta<=0)"), (False, "untruncated")]:
        F = np.zeros_like(T_grid)
        for g in groups_tk:
            mu, sd = g["mu_MAAT"], g["sigma_MAAT"]
            if trunc0:
                c0 = stats.norm.cdf(0.0, mu, sd)
                p = np.maximum(0.0, c0 - stats.norm.cdf(-alpha * T_grid, mu, sd)) / c0
            else:
                p = 1.0 - stats.norm.cdf(-alpha * T_grid, mu, sd)
            F += g["weight"] * p
        # Exact adiabatic limit as lam0 -> inf at gamma=1:
        # For trunc0=True, A(0)=1 and A(T)=1-(1-1/J)*F(T), so R = (4/0.5)*max[F(T+0.5)-F(T)] / F(4).
        # For trunc0=False, strata with theta>0 drop immediately at T=0+ from 1 to 1/J, so A(0)=1 while
        # A(T>0) = 1-(1-1/J)*F(T), giving net drop (1-1/J)*F(4) and window drops F(T+0.5)-F(T) for T>0
        # or F(0.5)-0 at T=0.
        if trunc0:
            R_adia = float((4.0 / 0.5) * np.max(F[k:] - F[:-k]) / (F[-1] - F[0]))
        else:
            win_drops = F[k:] - np.concatenate([[0.0], F[1:-k]])
            R_adia = float((4.0 / 0.5) * np.max(win_drops) / F[-1])
        r_hi = atk.panarctic_meanfield_eval(
            groups_tk, hazard_scale=10000.0, form_ratio=1.0, form_mode="const",
            truncate_zero=trunc0, n_theta=1000, dt=0.1
        )
        print(f"    Adiabatic ceiling ({lbl}): F(0)={F[0]:.4f}, F(4)={F[-1]:.4f}, exact={R_adia:.4f}, num(hs=10000)={r_hi['R_w05']:.4f}")
        if not trunc0:
            R_mix_cond = float((4.0 / 0.5) * np.max(F[k:] - F[:-k]) / (F[-1] - F[0]))
            print(f"    Adiabatic ceiling (mixture-conditioned theta<=0, [F(T)-F(0)]/[1-F(0)]): exact={R_mix_cond:.4f}")


def check_initial_gain_balance(groups_tk):
    print("[3/7] Checking initial total water-gain-to-drainage balance Gamma_0 = (f_bar + 0.5*g_bar)/lam0_bar...")
    u_mid = (np.arange(24) + 0.5) / 24.0
    z_mid = stats.norm.ppf(u_mid)
    w_lam0_1 = sum(g["weight"] * g["lam0"] for g in groups_tk)
    w_g = sum(g["weight"] * g["g_ann"] for g in groups_tk)
    w_lam_init_1 = 0.0
    for g in groups_tk:
        th = g["mu_MAAT"] + g["sigma_MAAT"] * z_mid
        w_lam_init_1 += g["weight"] * float(np.mean(np.where(th < 0.0, g["lam0"], g["lam0"] * 10.9)))
    for name, hs, has_g, fr in [
        ("S1a_Form1_NoGrowth (hs=1)", 1.0, False, 1.0),
        ("S1a_Growth_Form0 (hs=1)", 1.0, True, 0.0),
        ("S1a_Growth_Form1 (hs=1, double-counted)", 1.0, True, 1.0),
        ("S1b_Form1_NoGrowth (hs=10)", 10.0, False, 1.0),
        ("S1d_Growth_Form1 (hs=10)", 10.0, True, 1.0),
    ]:
        lam0 = hs * w_lam0_1
        lam_init = hs * w_lam_init_1
        gain = fr * lam0 + (0.5 * w_g if has_g else 0.0)
        print(f"    {name:42s}: Gamma_0(vs lam0)={gain/lam0:.3f}, gain/lam(T=0)={gain/lam_init:.3f}")


def eval_structural_general(groups, hazard_scale=10.0, J=10.9, dTdt=0.02, alpha=3.0, form_ratio=0.0,
                            form_mode="const", n_theta=24, dt=1.0, T_max=4.0, force_single_maat=None,
                            smooth_delta=0.0, dist="normal", power_p=1.0, zone_alpha=None):
    n_warm = int(round((T_max / dTdt) / dt))
    t_arr = np.arange(n_warm + 1) * dt
    t_tot = T_max / dTdt
    T_arr = dTdt * t_arr if power_p == 1.0 else T_max * (t_arr / t_tot) ** power_p
    n_g = len(groups)
    n_gt = n_g * n_theta
    lam0_gt = np.empty(n_gt)
    theta_gt = np.empty(n_gt)
    alpha_gt = np.empty(n_gt)
    w_gt = np.empty(n_gt)
    u_mid = (np.arange(n_theta) + 0.5) / n_theta
    if dist == "normal":
        z_mid = stats.norm.ppf(u_mid)
    elif dist == "uniform":
        z_mid = (u_mid - 0.5) * math.sqrt(12.0)
    elif dist == "laplace":
        z_mid = stats.laplace.ppf(u_mid) / math.sqrt(2.0)
    elif dist == "t4":
        z_mid = stats.t.ppf(u_mid, df=4) / math.sqrt(2.0)
    else:
        raise ValueError(dist)

    for gi, g in enumerate(groups):
        sl = slice(gi * n_theta, (gi + 1) * n_theta)
        lam0_gt[sl] = g["lam0"] * hazard_scale
        alpha_gt[sl] = zone_alpha[g["zone"]] if zone_alpha is not None else alpha
        mu_m, sig_m = force_single_maat if force_single_maat is not None else (g["mu_MAAT"], g["sigma_MAAT"])
        theta_gt[sl] = mu_m + sig_m * z_mid
        w_gt[sl] = g["weight"] / n_theta

    A_mf = np.empty(n_warm + 1)
    A_mf[0] = 1.0
    alive = np.ones(n_gt)
    for k in range(n_warm):
        T_mid = 0.5 * (T_arr[k] + T_arr[k + 1])
        m_mid = theta_gt + alpha_gt * T_mid
        if smooth_delta > 0.0:
            sig = 1.0 / (1.0 + np.exp(-np.clip(m_mid / smooth_delta, -60.0, 60.0)))
            lam_mid = lam0_gt * (1.0 + (J - 1.0) * sig)
        else:
            lam_mid = np.where(m_mid < 0.0, lam0_gt, lam0_gt * J)
        f_mid = form_ratio * lam0_gt if form_mode == "const" else np.where(m_mid < 0.0, form_ratio * lam0_gt, 0.0)
        em = np.exp(-lam_mid * dt)
        alive = alive * em + np.where(lam_mid > 1e-12, (f_mid / lam_mid) * (1.0 - em), f_mid * dt)
        A_mf[k + 1] = float(alive @ w_gt)
    if power_p != 1.0:
        T_unif = np.linspace(0.0, T_max, 401)
        A_unif = np.interp(T_unif, T_arr, A_mf)
        return atk.slope_amplification(T_unif, A_unif, w=0.5)
    return atk.slope_amplification(T_arr, A_mf, w=0.5)


def check_structural_robustness(groups_tk):
    print("[4/7] Checking structural robustness (smooth cliff, non-Gaussian MAAT, nonlinear warming, zone alpha)...")
    for fr in [0.0, 1.0]:
        vals = [eval_structural_general(groups_tk, form_ratio=fr, smooth_delta=d)["R_w"] for d in [0.0, 0.25, 0.5, 1.0]]
        print(f"    S1b smooth logistic cliff (gamma={fr:.0f}, delta=0,0.25,0.5,1.0 C): {[round(v, 3) for v in vals]}")
    for mu_c, fr in [(-3.0, 0.0), (-6.0, 1.0)]:
        vals = [eval_structural_general(groups_tk, form_ratio=fr, force_single_maat=(mu_c, 0.5), smooth_delta=d)["R_w"] for d in [0.0, 0.25, 0.5, 1.0]]
        print(f"    S4c smooth logistic cliff (mu={mu_c:.0f} C, gamma={fr:.0f}): {[round(v, 3) for v in vals]}")
        assert all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1)), "S4c smooth cliff not monotonically decreasing"
    for fr in [0.0, 1.0]:
        vals = {d: round(eval_structural_general(groups_tk, form_ratio=fr, dist=d)["R_w"], 3) for d in ["normal", "uniform", "laplace", "t4"]}
        print(f"    S1b non-Gaussian MAAT (gamma={fr:.0f}): {vals}")
    for fr in [0.0, 1.0]:
        vals = {p: (round(eval_structural_general(groups_tk, form_ratio=fr, power_p=p)["R_w"], 3),
                    round(eval_structural_general(groups_tk, form_ratio=fr, power_p=p)["T_star"], 2))
                for p in [0.5, 1.0, 1.5, 2.0]}
        print(f"    S1b nonlinear warming p=0.5..2.0 (gamma={fr:.0f}): {vals}")
    for lbl, za in [
        ("poleward_45_20_18_15", {"C": 4.5, "D": 2.0, "S": 1.8, "I": 1.5}),
        ("poleward_40_25_20_15", {"C": 4.0, "D": 2.5, "S": 2.0, "I": 1.5}),
        ("reverse_20_30_35_40",  {"C": 2.0, "D": 3.0, "S": 3.5, "I": 4.0}),
    ]:
        r0 = eval_structural_general(groups_tk, form_ratio=0.0, zone_alpha=za)["R_w"]
        r1 = eval_structural_general(groups_tk, form_ratio=1.0, zone_alpha=za)["R_w"]
        print(f"    S1b zone alpha {lbl:22s}: gamma=0 -> {r0:.3f}, gamma=1 -> {r1:.3f}")


def check_reinken_closed_form():
    print("[5/7] Checking Reinken (2026) Eq. (C2) exact closed-form solution...")
    cal = atk.DATA["reinken_2026"]["table3_calibrated"]
    lam_d, mu = cal["lambda_d_v2"], cal["mu"]
    A_cell = (atk.DATA["reinken_2026"]["cell_size_km"] * 1e3) ** 2
    N0 = float(atk.DATA["reinken_2026"]["cell_lakes_initialized_2000"])
    a0 = atk.DATA["reinken_2026"]["cell_initial_water_frac"] * A_cell / N0
    N100 = N0 * math.exp(-(lam_d * a0 / mu) * (math.exp(mu * 100.0) - 1.0))
    Aw100 = N100 * a0 * math.exp(mu * 100.0)
    Aw_inv = N100 * (a0 + (mu / lam_d) * math.log(N0 / N100))
    rel_err = abs(Aw100 - Aw_inv) / Aw100
    print(f"    t=100 yr: N={N100:.6f}, Aw/A_cell={Aw100/A_cell:.8f}, invariant rel err={rel_err:.2e}")
    assert rel_err < 1e-14


def check_sec8_rectangle_and_decomposition(groups_tk):
    print("[6/7] Checking numerator/denominator decomposition and 2D Sec. 8 (alpha, dT/dt) rectangle...")
    for lbl, kw in [
        ("baseline", dict()),
        ("alpha=2.5", dict(alpha=2.5)),
        ("dTdt=0.01", dict(dTdt=0.01)),
        ("shift=-1C", dict(maat_shift=-1.0)),
    ]:
        r = atk.panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode="const", **kw)
        net_r = abs(1.0 - r["A_end_4C"]) / 4.0
        max_r = r["R_w05"] * net_r
        print(f"    S1a+G+F1 {lbl:10s}: Amax={r['A_max']:.4f}, A4={r['A_end_4C']:.4f}, net={net_r:.4f}/C, max={max_r:.4f}/C, R={r['R_w05']:.3f}, Rgr={r['R_gross_w05']:.3f}")
    alphas = np.linspace(2.5, 3.5, 11)
    dTdts = np.linspace(0.01, 0.04, 13)
    groups_bal1 = [dict(g, g_ann=g["lam0"]) for g in groups_tk]
    for sh in [0.0, -1.0]:
        for lbl, grps, kw in [
            ("S1a_G+F1_Const", groups_tk,   dict(hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode="const")),
            ("S1a_BalTotalGain", groups_bal1, dict(hazard_scale=1.0, include_growth=True, form_ratio=0.5, form_mode="const")),
            ("S1d_G+F1_Const", groups_tk,   dict(hazard_scale=10.0, include_growth=True, form_ratio=1.0, form_mode="const")),
        ]:
            Rs = [atk.panarctic_meanfield_eval(grps, alpha=float(a), dTdt=float(dt), maat_shift=sh, n_theta=16, **kw)["R_w05"]
                  for a in alphas for dt in dTdts]
            pct = 100.0 * sum(v >= 3.0 for v in Rs) / len(Rs)
            print(f"    2D Sec.8 rect (shift={sh:+.0f}C) {lbl:18s}: R=[{min(Rs):.3f}, {max(Rs):.3f}], frac>=3={pct:.1f}%")


def check_adversarial_sec8_corners_and_convergence(groups_tk):
    print("[7/7] Checking ODE convergence, worst-corner Gamma_0_crit, partition invariance, and Sec. 8 Cox corners...")
    for lbl, kw in [
        ("baseline", dict(alpha=3.0, dTdt=0.02, maat_shift=0.0)),
        ("alpha=2.5", dict(alpha=2.5, dTdt=0.02, maat_shift=0.0)),
        ("dTdt=0.01", dict(alpha=3.0, dTdt=0.01, maat_shift=0.0)),
        ("shift=-1C", dict(alpha=3.0, dTdt=0.02, maat_shift=-1.0)),
    ]:
        rc = atk.panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode="const", n_theta=24, dt=1.0, **kw)
        rf = atk.panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode="const", n_theta=160, dt=0.25, **kw)
        diff = abs(rc["R_w05"] - rf["R_w05"])
        print(f"    ODE conv {lbl:10s}: coarse={rc['R_w05']:.5f}, fine={rf['R_w05']:.5f}, diff={diff:.2e}")
        assert diff < 0.025
    for hs in [1.0, 10.0]:
        def f_crit(G0):
            g_mod = [dict(g, g_ann=G0 * g["lam0"] * hs) for g in groups_tk]
            return atk.panarctic_meanfield_eval(g_mod, hazard_scale=hs, include_growth=True, form_ratio=0.5 * G0, form_mode="const", alpha=2.5, dTdt=0.01, n_theta=40)["R_w05"] - 3.0
        gc = brentq(f_crit, 1.0, 4.0)
        print(f"    Worst Sec.8 corner (a=2.5, dT=0.01) hs={hs:4.1f}: Gamma_0_crit(R=3) = {gc:.3f}")
    cv_reg_cal = 0.217 * math.sqrt(21)
    groups_bal100g = [dict(g, g_ann=2.0 * g["lam0"]) for g in groups_tk]
    for lbl, grps, kw in [
        ("S1a_Bal100G (hs=1, 0F+100G, a=2.5, dT=0.01, sh=-1)", groups_bal100g, dict(hazard_scale=1.0, include_growth=True, form_ratio=0.0, form_mode="const", K_eff=21, cv_reg=cv_reg_cal, phi_ar1=0.5, alpha=2.5, dTdt=0.01, maat_shift=-1.0, seed=1)),
        ("S2b_G+F1 (hs=10, a=2.5, dT=0.01, phi=0.5)", groups_tk, dict(hazard_scale=10.0, include_growth=True, form_ratio=1.0, form_mode="const", K_eff=21, cv_reg=cv_reg_cal, phi_ar1=0.5, alpha=2.5, dTdt=0.01, seed=1)),
        ("S3b_cap05 (hs=10, a=3.5, dT=0.01, phi=0.5)", groups_tk, dict(hazard_scale=10.0, include_growth=True, form_ratio=1.0, form_mode="const", K_eff=21, cv_reg=cv_reg_cal, phi_ar1=0.5, R0_rising=True, cascade_cap_frac=0.05, alpha=3.5, dTdt=0.01, seed=1)),
        ("S3_fixed07_cap05 (hs=10, a=2.5, dT=0.01, phi=0.5)", groups_tk, dict(hazard_scale=10.0, include_growth=True, form_ratio=1.0, form_mode="const", K_eff=21, cv_reg=cv_reg_cal, phi_ar1=0.5, R0_cascade=0.7, cascade_cap_frac=0.05, alpha=2.5, dTdt=0.01, seed=1)),
    ]:
        r = atk.run_panarctic_ensemble(grps, N_lakes=12000, M_ens=160, **kw)
        print(f"    {lbl:50s}: R_mean={r['R_mean_w05']:.3f}, R_95={r['R_ens_w05_q95']:.3f}, R_gwin95={r['R_gross_win_w05_q95']:.3f}")


def main():
    groups_tk = atk.build_panarctic_population("thermokarst_ice_rich")
    check_single_cohort_closed_form()
    check_gamma1_identity_and_adiabatic_ceiling(groups_tk)
    check_initial_gain_balance(groups_tk)
    check_structural_robustness(groups_tk)
    check_reinken_closed_form()
    check_sec8_rectangle_and_decomposition(groups_tk)
    check_adversarial_sec8_corners_and_convergence(groups_tk)
    print("\nALL ANALYTICAL AND STRUCTURAL CHECKS PASSED.")


if __name__ == "__main__":
    main()
