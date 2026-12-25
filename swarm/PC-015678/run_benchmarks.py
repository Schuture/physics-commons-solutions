#!/usr/bin/env python3
"""Benchmark & validation suite for nonlocal_sro.py:
  1. Reproduces Landaeta et al. (2312.05129) Fig. 4(b,c) vertical and horizontal curves.
  2. Reproduces Roising et al. (2404.19365) Fig. 4(c) simple d_{x^2-y^2} curve.
  3. Checks exact analytic T=0 kernel vs low-T Matsubara sum.
  4. Checks local T-linear limit, Kosztin-Leggett T^2 limit, and Kusunose-Sigrist T^2 ln(T*/T) limit.
  5. Checks Roising Eq. (1) denominator typo (1+dK vs K0+dK) and specular vs diffuse BC.
  6. Checks 2D (kz=0) vs 3D (kz-warped) FS properties and bare lambda_0.
"""
import json
import os
import time
import numpy as np
from nonlocal_sro import (
    KB_MEV_PER_K, build_fermi_surface, make_q_grid, make_gap_fn,
    eval_K0_exact, eval_K_matsubara, delta_lambda_exact_diff,
    landaeta_reference_curve, compute_curve, gap_temp_factor,
    penetration_depth_from_K,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    t0 = time.time()
    ext = json.load(open(os.path.join(HERE, "data_extracted.json")))

    print("=== 1. Landaeta et al. (2312.05129) FIG 4(b,c) reproduction ===")
    for panel, key_v, key_h, is_sq in [
        ("b", "landaeta_theory_vertical_b", "landaeta_theory_horizontal_b", False),
        ("c", "landaeta_theory_vertical_c", "landaeta_theory_horizontal_c", True),
    ]:
        pv = np.array(ext["fig4_landaeta"][key_v])
        ph = np.array(ext["fig4_landaeta"][key_h])
        tv = np.sqrt(np.maximum(pv[:, 0], 1e-10)) if is_sq else pv[:, 0]
        th = np.sqrt(np.maximum(ph[:, 0], 1e-10)) if is_sq else ph[:, 0]
        mv = (tv >= 0.02) & (tv <= 0.49)
        mh = (th >= 0.02) & (th <= 0.49)
        cv = landaeta_reference_curve(tv[mv], "vertical", kappa0=1.92, ratio_2d_tc=3.53, q_max=4000.0, n_q=200)
        ch = landaeta_reference_curve(th[mh], "horizontal", kappa0=1.92, ratio_2d_tc=3.53, q_max=4000.0, n_q=200)
        ev = cv - pv[mv, 1]
        eh = ch - ph[mh, 1]
        print(f"Panel {panel} vertical  (n={np.sum(mv)}): max|diff|={np.max(np.abs(ev)):.5f}, rms={np.sqrt(np.mean(ev**2)):.5f}")
        print(f"Panel {panel} horizontal(n={np.sum(mh)}): max|diff|={np.max(np.abs(eh)):.5f}, rms={np.sqrt(np.mean(eh**2)):.5f}")
        # Also test with Delta0 = 3.53/2 kBTc, Delta0 in T*! Print sample points at T/Tc=0.1, 0.2, 0.3, 0.4, 0.5
        ts = np.array([0.04, 0.1, 0.2, 0.3, 0.4, 0.5])
        rv = landaeta_reference_curve(ts, "vertical", kappa0=1.92, ratio_2d_tc=3.53, q_max=4000.0, n_q=200)
        rh = landaeta_reference_curve(ts, "horizontal", kappa0=1.92, ratio_2d_tc=3.53, q_max=4000.0, n_q=200)
        if panel == "c":
            for ti, vi, hi in zip(ts, rv, rh):
                print(f"  T/Tc={ti:.2f}: vert={vi:.5f}, horiz={hi:.5f}, ratio h/v={hi/vi:.3f}")

    print("\n=== 2. Tight-binding FS benchmark (2D kz=0 vs 3D kz-warped) ===")
    fs2d = build_fermi_surface(n_th=128, n_kz=1, kz_mode="2d")
    fs3d = build_fermi_surface(n_th=128, n_kz=16, kz_mode="3d")
    print("2D meta:", json.dumps(fs2d["meta"], indent=2))
    print("3D meta:", json.dumps(fs3d["meta"], indent=2))

    print("\n=== 3. Roising et al. (2404.19365) Fig. 4(c) reproduction ===")
    rm = np.array(ext["roising_fig4c"]["roising_fig4c_model_dwave"])
    t_rm = np.sqrt(rm[:, 0])
    gap_d = {"kind": "b1g_cos2th", "gaps_meV": [0.35, 0.35, 0.175]}

    # Test Convention A (lam0=134 nm, v_F in eV*A) vs Convention B (Roising Eq. 2: alpha = pi*Delta0*q_tilde/(2*kappa0)*vy/vbar)
    vbar_meVA = fs2d["meta"]["vbar_eVA"] * 1000.0
    alpha_scale_B = (np.pi * 0.35 / (2.0 * 1.92)) / (vbar_meVA / (2.0 * 1340.0))
    # Also check using Roising Eq. (2) with v_F(theta)/vbar vs exact vy, AND using lam0 = kappa0 * vbar / (pi * Delta0)!
    res_A = compute_curve(fs2d, gap_d, t_rm, Tc=1.5, lam0_nm=134.0, q_max=4000.0, n_q=200, alpha_scale=1.0)
    res_B = compute_curve(fs2d, gap_d, t_rm, Tc=1.5, lam0_nm=134.0, q_max=4000.0, n_q=200, alpha_scale=alpha_scale_B)
    # Also check Roising with exact 0.35/0.35/0.175 and their typo 1+dK, and with 2*hat_p_par^2 (cos^2 th) vs vx^2/<vx^2>
    qs, ws = make_q_grid(q_max=4000.0, n_q=200)
    d0 = np.abs(make_gap_fn(gap_d)(fs2d["kx"], fs2d["ky"], fs2d["kz"], fs2d["theta"], fs2d["band_id"]))
    K0_B = eval_K0_exact(qs, d0, fs2d["vy"], fs2d["weight_k"], lam0_nm=134.0 / alpha_scale_B)
    dl_B_typo = []
    for t in t_rm:
        KT = eval_K_matsubara(qs, t * 1.5, d0 * gap_temp_factor(t), fs2d["vy"], fs2d["weight_k"],
                              lam0_nm=134.0 / alpha_scale_B)
        dl_B_typo.append(delta_lambda_exact_diff(qs, ws, KT, K0_B, bc="specular", roising_typo=True))
    # Fix: compute K0_A with alpha_scale=1 and K0_B with lam0_nm_eff = 134/alpha_scale_B!
    res_B_fixed = compute_curve(fs2d, gap_d, t_rm, Tc=1.5, lam0_nm=134.0 / alpha_scale_B, q_max=4000.0, n_q=200)
    # Also check alpha_scale corresponding to lam0_nm = 134.0 with Delta_0 = 0.228 (BCS) or 0.35 with weight_dos*2*cos^2(th)
    w_roising = fs2d["weight_dos"] * 2.0 * np.cos(fs2d["theta"]) ** 2
    w_roising /= np.sum(w_roising)
    K0_R = eval_K0_exact(qs, d0, fs2d["vy"], w_roising, lam0_nm=134.0 / alpha_scale_B)
    dl_R = []
    for t in t_rm:
        KT = eval_K_matsubara(qs, t * 1.5, d0 * gap_temp_factor(t), fs2d["vy"], w_roising, lam0_nm=134.0 / alpha_scale_B)
        dl_R.append(delta_lambda_exact_diff(qs, ws, KT, K0_R, bc="specular", roising_typo=False))
    dl_R_A = []
    K0_RA = eval_K0_exact(qs, d0, fs2d["vy"], w_roising, lam0_nm=134.0)
    for t in t_rm:
        KT = eval_K_matsubara(qs, t * 1.5, d0 * gap_temp_factor(t), fs2d["vy"], w_roising, lam0_nm=134.0)
        dl_R_A.append(delta_lambda_exact_diff(qs, ws, KT, K0_RA, bc="specular", roising_typo=False))
    # Also check Roising Eq. (2) literally: alpha = pi*Delta0*q_tilde/(2*kappa0) * sin(theta) (independent of v_F magnitude!)
    vy_unit_sin = vbar_meVA * np.sin(fs2d["theta"])
    lam0_R_eq2 = 134.0 / alpha_scale_B
    K0_R2 = eval_K0_exact(qs, d0, vy_unit_sin, w_roising, lam0_nm=lam0_R_eq2)
    dl_R2 = []
    for t in t_rm:
        KT = eval_K_matsubara(qs, t * 1.5, d0 * gap_temp_factor(t), vy_unit_sin, w_roising, lam0_nm=lam0_R_eq2)
        dl_R2.append(delta_lambda_exact_diff(qs, ws, KT, K0_R2, bc="specular", roising_typo=False))

    # Also test exact gap_a/b/g with vy_unit_sin and weight_k
    K0_R3 = eval_K0_exact(qs, d0, vy_unit_sin, fs2d["weight_k"], lam0_nm=lam0_R_eq2)
    dl_R3 = []
    for t in t_rm:
        KT = eval_K_matsubara(qs, t * 1.5, d0 * gap_temp_factor(t), vy_unit_sin, fs2d["weight_k"], lam0_nm=lam0_R_eq2)
        dl_R3.append(delta_lambda_exact_diff(qs, ws, KT, K0_R3, bc="specular", roising_typo=False))

    # Also test with alpha_B in K0 and KT consistently using typo=True (Eq. 1 literally)
    # Print comparison
    for label, arr in [
        ("Conv A (lam0=134nm, exact vy, wk)", np.array(res_A["dlambda_over_lam0"])),
        ("Conv B (a_sc=1.55, exact vy, wk)", np.array(res_B_fixed["dlambda_over_lam0"])),
        ("Conv B + Roising Eq(1) typo", np.array(dl_B_typo)),
        ("Conv B + w_roising(2cos^2)", np.array(dl_R)),
        ("Conv A + w_roising(2cos^2)", np.array(dl_R_A)),
        ("Conv B + sin(th)*vbar + w_roising", np.array(dl_R2)),
        ("Conv B + sin(th)*vbar + wk", np.array(dl_R3)),
    ]:
        diff = arr - rm[:, 1]
        print(f"  {label:38s}: max|diff|={np.max(np.abs(diff)):.5f}, rms={np.sqrt(np.mean(diff**2)):.5f}, at T/Tc=0.2:{arr[4]:.5f}(ref {rm[4,1]:.5f}), 0.5:{arr[13]:.5f}(ref {rm[13,1]:.5f}), 0.8:{arr[-1]:.5f}(ref {rm[-1,1]:.5f})")

    print("\n=== 4. Exact analytic K(q,0) vs low-T Matsubara & limiting laws ===")
    # Check K0 vs Matsubara at T = 0.005 Tc on q_grid subset
    q_chk = np.array([0.0, 0.1, 1.0, 10.0, 100.0, 1000.0])
    K0_chk = eval_K0_exact(q_chk, d0, fs2d["vy"], fs2d["weight_k"], lam0_nm=134.0)
    KM_chk = eval_K_matsubara(q_chk, 0.005 * 1.5, d0, fs2d["vy"], fs2d["weight_k"], lam0_nm=134.0, n_mats_min=200, n_mats_factor=20.0)
    print(f"K0 exact vs Matsubara(T=0.005Tc): max|diff| = {np.max(np.abs(K0_chk - KM_chk)):.2e}")
    for qi, k0i, kmi in zip(q_chk, K0_chk, KM_chk):
        print(f"  q={qi:6.1f}: K0={k0i:.8f}, KM={kmi:.8f}, diff={k0i-kmi:+.2e}")
    print(f"  T=0 Pippard shift lambda(0)/lambda_L(0) = {res_A['lam0_Pippard_over_lamL']:.6f}")

    # Check local T-linear limit, KL T^2 limit, KS T^2 log(T*/T) limit on single-band cylinder
    # Build single-band isotropic cylinder analytically
    n_th_c, n_kz_c = 256, 128
    th_c = (np.arange(n_th_c) + 0.5) * 2 * np.pi / n_th_c
    kz_c = (np.arange(n_kz_c) + 0.5) * 2 * np.pi / n_kz_c
    TH, KZ = np.meshgrid(th_c, kz_c, indexing="ij")
    th_f, kz_f = TH.ravel(), KZ.ravel()
    wk_c = (2.0 * np.cos(th_f) ** 2) / (n_th_c * n_kz_c)
    D0 = 0.5 * 3.53 * KB_MEV_PER_K * 1.5  # BCS gap 0.2281 meV
    kappa0 = 1.92
    lam0_nm = 134.0
    vF_iso = np.pi * D0 * (lam0_nm * 10.0) / kappa0  # so xi_0 = lam0 / kappa0 EXACTLY!
    vy_iso = vF_iso * np.sin(th_f)
    qs_lim, ws_lim = make_q_grid(q_max=20000.0, n_q=320)

    # Local limit (lam0_nm -> 1e9 nm, i.e. q -> 0)
    t_loc = np.array([0.02, 0.04, 0.06])
    d_v_iso = np.abs(D0 * np.cos(2.0 * th_f))
    K0_loc = eval_K0_exact(qs_lim, d_v_iso, vy_iso, wk_c, lam0_nm=1e9)
    print("\nLocal limit check (vertical node, d_loc = log(2)*kB T/Delta0):")
    for t in t_loc:
        KT = eval_K_matsubara(qs_lim, t * 1.5, d_v_iso * gap_temp_factor(t), vy_iso, wk_c, lam0_nm=1e9)
        dl = delta_lambda_exact_diff(qs_lim, ws_lim, KT, K0_loc, bc="specular")
        theory = np.log(2.0) * (KB_MEV_PER_K * t * 1.5) / D0
        print(f"  T/Tc={t:.2f}: num={dl:.6f}, analytic={theory:.6f}, ratio={dl/theory:.5f}")

    # Nonlocal asymptotic limits at T/Tc = 0.02, 0.04, 0.08
    # KL vertical exact low-T coeff: (2/pi) int_0^inf dq (2 ln2 T/D0) F_v(q T*/T) / (1+q^2)^2
    # Wait: leading term as T->0: F_v(z) -> (6 zeta(3)/(pi^2 ln2)) z^-2 -> let's compare Matsubara vs landaeta_reference_curve!
    t_nl = np.array([0.02, 0.04, 0.08])
    d_h_iso = np.abs(D0 * np.sin(kz_f))
    K0_v = eval_K0_exact(qs_lim, d_v_iso, vy_iso, wk_c, lam0_nm=lam0_nm)
    K0_h = eval_K0_exact(qs_lim, d_h_iso, vy_iso, wk_c, lam0_nm=lam0_nm)
    print("\nNonlocal vertical (Matsubara vs Landaeta Eq. S26) and horizontal (Matsubara vs Eq. S26):")
    for t in t_nl:
        KT_v = eval_K_matsubara(qs_lim, t * 1.5, d_v_iso * gap_temp_factor(t), vy_iso, wk_c, lam0_nm=lam0_nm)
        KT_h = eval_K_matsubara(qs_lim, t * 1.5, d_h_iso * gap_temp_factor(t), vy_iso, wk_c, lam0_nm=lam0_nm)
        dl_v = delta_lambda_exact_diff(qs_lim, ws_lim, KT_v, K0_v, bc="specular")
        dl_h = delta_lambda_exact_diff(qs_lim, ws_lim, KT_h, K0_h, bc="specular")
        ref_v = landaeta_reference_curve([t], "vertical", kappa0=kappa0, ratio_2d_tc=3.53, q_max=20000.0, n_q=320)[0]
        ref_h = landaeta_reference_curve([t], "horizontal", kappa0=kappa0, ratio_2d_tc=3.53, q_max=20000.0, n_q=320)[0]
        # Pure Kosztin-Leggett exact low-T coeff: for F_v(z) with z = q*T*/T, int_0^inf F_v(q T*/T)/(1+q^2)^2 dq -> (T/T*) * int_0^inf F_v(z) dz
        print(f"  T/Tc={t:.2f}: vert num={dl_v:.6f} ref={ref_v:.6f} (ratio {dl_v/ref_v:.4f}) | horiz num={dl_h:.6f} ref={ref_h:.6f} (ratio {dl_h/ref_h:.4f})")

    # Check diffuse vs specular for vertical & horizontal at T/Tc = 0.04, 0.1, 0.2, 0.3, 0.4, 0.5
    ts_bc = np.array([0.04, 0.1, 0.2, 0.3, 0.4, 0.5])
    vs_spec = landaeta_reference_curve(ts_bc, "vertical", bc="specular", q_max=4000.0, n_q=200)
    vs_diff = landaeta_reference_curve(ts_bc, "vertical", bc="diffuse", q_max=4000.0, n_q=200)
    hs_spec = landaeta_reference_curve(ts_bc, "horizontal", bc="specular", q_max=4000.0, n_q=200)
    hs_diff = landaeta_reference_curve(ts_bc, "horizontal", bc="diffuse", q_max=4000.0, n_q=200)
    print("\nSpecular vs Diffuse boundary condition comparison (Landaeta single-band):")
    for ti, a, b, c, d in zip(ts_bc, vs_spec, vs_diff, hs_spec, hs_diff):
        print(f"  T/Tc={ti:.2f}: vert spec={a:.5f} diff={b:.5f} ({b/a:.3f}) | horiz spec={c:.5f} diff={d:.5f} ({d/c:.3f})")

    print(f"\nDone in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
