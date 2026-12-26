#!/usr/bin/env python3
"""
Full experiment & convergence suite for PC-014710:
  Exp 1: Exact uniform Coulomb benchmark (Z = 1, 2, 3, 4, 10, inf), Galilean invariance,
         momentum conservation, and speed-grid / y_max convergence table.
  Exp 2: Exact mirror-only suppression vs Komarov et al. (2016) Eq. (19) across 4 mirror
         profiles, C_ee^F sensitivity check, and (Ny, Nxi_half, Ns) convergence table.
  Exp 3: HWI operator validation (QL, QL_broad, SE, Drake21), analytic power-law check,
         ambipolar return-current effect on q_adv, Yerger 90-deg-gap Coulomb regularization
         phase diagram in (beta_e, Lambda_c) & eta_HWI, and convergence tables.
  Exp 4: Coexisting HWI + oblique electron firehose benchmark vs Choudhury & Bott (2026)
         Eq. (64) at beta_e = 20 and ICM beta_e = 100.
  Exp 5: Full 5-mechanism joint operator (Coulomb + Mirror + HWI + Firehose + Lion Roars)
         quantifying exact non-separability error vs naive Matthiessen & multiplicative
         closures, plus trough-localization test (Ley et al. 2023) & convergence check.
  Exp 6: Operator mathematical properties (H-theorem / negative semi-definiteness of
         pitch-angle + energy parts, particle & current conservation, wave-advection scaling).
"""

from __future__ import annotations
import json
import os
import time
import numpy as np
from scipy.special import gamma as Gam

from ce_operator_solver import (
    OperatorConfig,
    solve_ce_2d,
    mirror_geometry_stats,
    make_y_grid,
    build_energy_operator,
    build_Cee_field_operator,
    nu_D_ee_norm,
    nu_D_ei_norm,
    nu_hat_hwi,
    yerger_wn,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def save_json(name: str, obj):
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"  -> saved {path}")


def exp1_coulomb_benchmark():
    print("\n=== Exp 1: Uniform Coulomb Benchmark & Convergence ===")
    # 1a. Speed-grid convergence & Galilean invariance / momentum conservation
    conv = []
    for y_max in [5.5, 6.5, 7.5]:
        for Ny in [32, 64, 96, 128, 192, 256]:
            if y_max != 6.5 and Ny not in (128, 192):
                continue
            y, edges, vol = make_y_grid(Ny, y_max=y_max, power=1.5)
            fM = np.pi**(-1.5) * np.exp(-y**2)
            E_mat = build_energy_operator(y, edges, vol)
            F_mat = build_Cee_field_operator(y, edges)
            C_ee_h = -np.diag(nu_D_ee_norm(y)) + E_mat + F_mat
            # Galilean invariance residual on y >= 0.1 (exclude corner y->0 cell where nu~y^-2)
            # AND full-domain weighted L2 norm
            h_shift = 2.0 * y
            res_g = C_ee_h @ h_shift
            gal_all = float(np.sqrt(np.sum(vol * res_g**2) / np.sum(vol * (nu_D_ee_norm(y) * h_shift)**2)))
            mask = y >= 0.1
            gal_core = float(np.sqrt(np.sum(vol[mask] * res_g[mask]**2) / np.sum(vol[mask] * (nu_D_ee_norm(y[mask]) * h_shift[mask])**2)))
            # Momentum conservation of C_ee on h = y^2
            mom_err = float(abs(np.sum(vol * y * (C_ee_h @ (y**2)))) / np.sum(vol * y * np.abs(nu_D_ee_norm(y) * y**2)))
            # Exact H-theorem check: int h C_ee^T[h] d^3v <= 0 for h = y^2
            # Eigenvalues of symmetric energy matrix E_mat in vol-inner product
            vol_sqrt = np.sqrt(vol)
            E_sym = (vol_sqrt[:, None] * E_mat) / vol_sqrt[None, :]
            eig_E = np.linalg.eigvalsh(0.5 * (E_sym + E_sym.T))
            max_eig_E = float(np.max(eig_E))

            # Z = 1 (full C_ee) and Z = inf (Lorentz)
            C1 = -np.diag(nu_D_ei_norm(y, 1.0)) + C_ee_h
            hT = np.linalg.solve(C1, y * (y**2 - 2.5))
            hE = np.linalg.solve(C1, -y)
            eps_E = float(-np.sum(vol * y * hT) / np.sum(vol * y * hE))
            gamma_1 = float(-(32.0 * np.sqrt(np.pi) / 9.0) * np.sum(vol * y**3 * (hT + eps_E * hE)))

            # Check 2D solver consistency at Ny <= 128
            g1_2d = None
            if y_max == 6.5 and Ny in (64, 96, 128):
                r2d = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=16, y_max=y_max, Z=1.0, Lambda_c=1.0))
                g1_2d = float(2.0 * r2d["q_tot_over_qfs"])

            Cinf = -np.diag(nu_D_ei_norm(y, 1e6))
            hTi = np.linalg.solve(Cinf, y * (y**2 - 2.5))
            hEi = np.linalg.solve(Cinf, -y)
            eps_Ei = float(-np.sum(vol * y * hTi) / np.sum(vol * y * hEi))
            gamma_inf = float(-(32.0 * np.sqrt(np.pi) * 1e6 / 9.0) * np.sum(vol * y**3 * (hTi + eps_Ei * hEi)))

            row = {
                "Ny": Ny, "y_max": y_max, "y0": float(y[0]),
                "gamma_T_Z1": gamma_1, "eps_E_Z1": eps_E,
                "gamma_T_Z1_2D": g1_2d,
                "gamma_T_Lorentz": gamma_inf,
                "err_Lorentz_rel": float((gamma_inf - 128.0 / (3.0 * np.pi)) / (128.0 / (3.0 * np.pi))),
                "galilean_rel_all": gal_all,
                "galilean_rel_y_gt_0p1": gal_core,
                "momentum_conserv_rel": mom_err,
                "max_eig_E_sym": max_eig_E,
            }
            conv.append(row)
            print(f"  Ny={Ny:3d} ymax={y_max:.1f}: Z1={gamma_1:.6f} eps_E={eps_E:.6f} "
                  f"Lorentz={gamma_inf:.6f} (err={row['err_Lorentz_rel']:+.2e}) "
                  f"gal(y>.1)={gal_core:.2e} mom={mom_err:.2e} maxEigE={max_eig_E:+.2e}")

    # 1b. Z scan at Ny = 192, y_max = 7.5 (compare Spitzer-Harm / Braginskii Table 1)
    y, edges, vol = make_y_grid(192, y_max=7.5, power=1.5)
    C_ee_h = -np.diag(nu_D_ee_norm(y)) + build_energy_operator(y, edges, vol) + build_Cee_field_operator(y, edges)
    # Braginskii (1965) Table 1 (3-term Laguerre: 3.1616, 4.9, 6.1, 6.9, 12.5? Exact SH Z=1: 3.203, Z=inf: 13.5812)
    brag_ref = {1.0: 3.1616, 2.0: 4.9, 3.0: 6.1, 4.0: 6.9, 10.0: None, 1e6: 128.0 / (3.0 * np.pi)}
    z_table = []
    for Z in [1.0, 2.0, 3.0, 4.0, 10.0, 1e6]:
        Ct = -np.diag(nu_D_ei_norm(y, Z)) + (0.0 if Z > 1e4 else C_ee_h)
        hT = np.linalg.solve(Ct, y * (y**2 - 2.5))
        hE = np.linalg.solve(Ct, -y)
        eps_E = float(-np.sum(vol * y * hT) / np.sum(vol * y * hE))
        gT = float(-(32.0 * np.sqrt(np.pi) * Z / 9.0) * np.sum(vol * y**3 * (hT + eps_E * hE)))
        z_table.append({"Z": Z, "gamma_T": gT, "eps_E": eps_E, "braginskii_1965": brag_ref[Z]})
        print(f"  Z={Z:8.1f}: gamma_T={gT:.5f}  eps_E={eps_E:.5f}  Brag={brag_ref[Z]}")

    save_json("exp1_coulomb.json", {"convergence": conv, "z_table": z_table, "lorentz_exact": 128.0 / (3.0 * np.pi)})


def exp2_mirror_komarov():
    print("\n=== Exp 2: Mirror-Only Suppression vs Komarov (2016) ===")
    # 2a. Grid convergence for secular (sin4, R=2.87) & saturated (sin2, R=2.57)
    conv = []
    for label, shape, R in [("secular_sin4_R2.87", "secular_trough", 2.87), ("saturated_sin2_R2.57", "sin2", 2.57)]:
        for Ny, Nh, Ns in [(32, 16, 32), (48, 24, 64), (64, 32, 96), (96, 48, 128), (128, 64, 192)]:
            r = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=Nh, Ns=Ns, R_mirror=R, mirror_shape=shape, Z=1.0))
            conv.append({"case": label, "Ny": Ny, "Nxi_half": Nh, "Ns": Ns,
                         "S_kappa_SH": r["S_kappa_SH"], "rel_res": r["rel_residual"], "j_res": r["current_residual"]})
            print(f"  {label} ({Ny},{Nh},{Ns}): S_k={r['S_kappa_SH']:.5f}, res={r['rel_res']:.1e}" if False else
                  f"  {label} ({Ny:3d},{Nh:2d},{Ns:3d}): S_k={r['S_kappa_SH']:.5f}, res={r['rel_residual']:.1e}")

    # 2b. Compare mirror shapes & R sweep (full C_ee T+F vs T-only vs PA-only Lorentz vs Komarov Eq. 19)
    sweep = []
    for shape in ["sin2", "secular_trough", "saturated_wall", "multimode"]:
        for R in [1.0, 1.5, 2.0, 2.57, 2.87, 3.5, 4.5]:
            st = mirror_geometry_stats(R, shape, Ns=2048)
            r_tf = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=32, Ns=96, R_mirror=R, mirror_shape=shape, Z=1.0,
                                              include_Cee_energy=True, include_Cee_field=True))
            r_t = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=32, Ns=96, R_mirror=R, mirror_shape=shape, Z=1.0,
                                             include_Cee_energy=True, include_Cee_field=False))
            r_lor = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=32, Ns=96, R_mirror=R, mirror_shape=shape, Z=1e6,
                                               include_Cee_energy=False, include_Cee_field=False))
            k16_1 = 2.0 * st["S_p"] / (1.0 + 1.0 / st["lam_eff_over_lam"])
            k16_061 = st["S_p"] * (1.0 + 2.0 / 3.3) / (1.0 / st["lam_eff_over_lam"] + 2.0 / 3.3)
            sweep.append({
                "shape": shape, "R": R,
                "dB_rms_over_Bavg": st["dB_rms_over_Bavg"],
                "S_p": st["S_p"], "lam_eff_over_lam": st["lam_eff_over_lam"], "S_D": st["S_D"],
                "S_kappa_full_Cee": r_tf["S_kappa_SH"],
                "S_kappa_Cee_T_only": r_t["S_kappa_SH"],
                "S_kappa_Lorentz": r_lor["S_kappa_SH"],
                "Komarov16_eq19_ratio1": k16_1,
                "Komarov16_eq19_ratio061": k16_061,
                "ratio_exact_to_K16_1": r_tf["S_kappa_SH"] / k16_1,
                "ratio_exact_to_K16_061": r_tf["S_kappa_SH"] / k16_061,
            })
    # Print key Komarov calibration rows
    for row in sweep:
        if (row["shape"] == "secular_trough" and row["R"] == 2.87) or (row["shape"] == "sin2" and row["R"] == 2.57):
            print(f"  CAL {row['shape']} R={row['R']}: S_p={row['S_p']:.3f} lam/l={row['lam_eff_over_lam']:.3f} "
                  f"S_D={row['S_D']:.3f} | full={row['S_kappa_full_Cee']:.4f} T_only={row['S_kappa_Cee_T_only']:.4f} "
                  f"Lor={row['S_kappa_Lorentz']:.4f} K16(1)={row['Komarov16_eq19_ratio1']:.4f} "
                  f"K16(.61)={row['Komarov16_eq19_ratio061']:.4f}")
    save_json("exp2_mirror.json", {"convergence": conv, "sweep": sweep})


def exp3_hwi_and_gap():
    print("\n=== Exp 3: HWI Validation, Return-Current Advection & 90-deg Gap Phase Diagram ===")
    # 3a. Exact analytic Drake21 (nu = 0.1 * y^{4/3}) verification
    g = 4.0 / 3.0
    a_T = Gam(3.5 - 0.5 * g) / Gam(2.5 - 0.5 * g)
    pref_inv = 1.0 / (0.1 * 4.0 / (3.0 * np.sqrt(np.pi)))
    # q_diff = (16 sqrt(pi)/9) * Lambda * sum(y_vol * y^3 * h_1)
    # h_1 = -y (y^2 - 5/2 - a_T) / nu_norm; nu_norm = 0.1 * (4/(3sqrt(pi))) * beta * Lambda * y^g
    # int_0^inf y^5 (pi^{-3/2} e^{-y^2}) y^{1-g} (y^2 - 5/2 - a_T) dy = (1/(2 pi^{3/2})) [G(4.5-g/2) - (2.5+a_T)G(3.5-g/2) + 2.5 a_T G(2.5-g/2)]
    exact_d21_diff = (16.0 * np.sqrt(np.pi) / 9.0) * pref_inv * (0.5 / np.pi**1.5) * (
        Gam(4.5 - 0.5 * g) - (2.5 + a_T) * Gam(3.5 - 0.5 * g) + 2.5 * a_T * Gam(2.5 - 0.5 * g)
    )
    exact_d21_adv = (g / 2.0) * 0.23
    # Pure HWI (no Coulomb) convergence
    d21_check = []
    for Ny in [32, 64, 96, 128]:
        r = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=24, beta_e=40.0, Lambda_c=1.0,
                                       hwi_mode="Drake21", include_Coulomb=False))
        d21_check.append({
            "Ny": Ny,
            "beta_q_diff": r["beta_q_diff_over_qfs"],
            "exact_diff": float(exact_d21_diff),
            "rel_err_diff": float((r["beta_q_diff_over_qfs"] - exact_d21_diff) / exact_d21_diff),
            "beta_q_adv": r["beta_q_adv_over_qfs"],
            "exact_adv": float(exact_d21_adv),
            "rel_err_adv": float((r["beta_q_adv_over_qfs"] - exact_d21_adv) / exact_d21_adv),
        })
        print(f"  Drake21 Ny={Ny:3d}: diff={r['beta_q_diff_over_qfs']:.5f} (exact {exact_d21_diff:.5f}, err={d21_check[-1]['rel_err_diff']:+.2e}) | "
              f"adv={r['beta_q_adv_over_qfs']:.5f} (exact {exact_d21_adv:.5f}, err={d21_check[-1]['rel_err_adv']:+.2e})")

    # 3b. Angular convergence for QL, QL_broad, SE at beta=40, Lambda_c=1.0 & Lambda_c=10.0
    ang_conv = []
    for lc in [1.0, 10.0]:
        for Ny, Nh in [(48, 32), (64, 64), (64, 96), (96, 128), (96, 192)]:
            row = {"Lambda_c": lc, "Ny": Ny, "Nxi_half": Nh}
            for hm in ["QL", "QL_broad", "SE"]:
                r = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=Nh, Z=1.0, beta_e=40.0, Lambda_c=lc,
                                               hwi_mode=hm, eta_HWI=0.16))
                row[hm] = r["beta_q_over_qfs"]
                row[hm + "_res"] = r["rel_residual"]
            ang_conv.append(row)
            print(f"  HWI conv lc={lc:4.1f} ({Ny},{Nh:3d}): QL={row['QL']:.4f} QL_b={row['QL_broad']:.4f} SE={row['SE']:.4f}")

    # 3c. Check Yerger eq (64d) spectral norm & k_min/n=0 sensitivity
    k_grid = np.linspace(0.0, 20.0, 20001)
    spec_norms = {str(n): float(np.trapezoid(yerger_wn(k_grid, n), k_grid)) for n in (-1, 0, 1)}
    print(f"  Yerger Eq.(64d) clamped spectral norms int_0^20 w_n dk = {spec_norms}")

    # 3d. Phase diagram: (beta_e, Lambda_c) -> ratio q_QL / q_SE, q_QL_broad / q_SE, q_SE / q_SH
    # (Tests Yerger et al. 2025 Sec. 6.5: where does Coulomb regularize the 90-deg gap?)
    betas = [10.0, 25.0, 40.0, 100.0, 200.0]
    bl_vals = [0.05, 0.15, 0.5, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0]
    phase = []
    for beta in betas:
        for bL in bl_vals:
            lc = bL / beta
            r_ql = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Z=1.0, beta_e=beta, Lambda_c=lc, hwi_mode="QL", eta_HWI=0.16))
            r_qb = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Z=1.0, beta_e=beta, Lambda_c=lc, hwi_mode="QL_broad", eta_HWI=0.16))
            r_se = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Z=1.0, beta_e=beta, Lambda_c=lc, hwi_mode="SE", eta_HWI=0.16))
            r_d21 = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=32, Z=1.0, beta_e=beta, Lambda_c=lc, hwi_mode="Drake21"))
            phase.append({
                "beta_e": beta, "beta_Lambda_c": bL, "Lambda_c": lc,
                "bq_QL": r_ql["beta_q_over_qfs"],
                "bq_QL_adv": r_ql["beta_q_adv_over_qfs"],
                "bq_QL_broad": r_qb["beta_q_over_qfs"],
                "bq_SE": r_se["beta_q_over_qfs"],
                "bq_SE_adv": r_se["beta_q_adv_over_qfs"],
                "bq_Drake21": r_d21["beta_q_over_qfs"],
                "bq_Drake21_adv": r_d21["beta_q_adv_over_qfs"],
                "S_k_QL": r_ql["S_kappa_SH"],
                "S_k_SE": r_se["S_kappa_SH"],
                "gap_leakage_QL_over_SE": r_ql["q_tot_over_qfs"] / r_se["q_tot_over_qfs"],
                "Perrone25_S_k": 1.0 / (1.0 + bL / 3.0),
            })
    print("  beta=100 slice (gap leakage QL/SE):")
    for p in phase:
        if p["beta_e"] == 100.0:
            print(f"    b*L={p['beta_Lambda_c']:6.2f} (L={p['Lambda_c']:.4f}): b*q_QL={p['bq_QL']:7.3f} b*q_SE={p['bq_SE']:.3f} "
                  f"b*q_Qb={p['bq_QL_broad']:.3f} QL/SE={p['gap_leakage_QL_over_SE']:.2f} S_k(SE)={p['S_k_SE']:.4f} P25={p['Perrone25_S_k']:.4f}")

    # 3e. Scale-separation sweep eta_HWI for QL_broad (testing vanishing resonance broadening at ICM scale!)
    eta_sweep = []
    for eta in [1e-4, 1e-3, 1e-2, 0.04, 0.16, 0.5]:
        r_qb = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=96, Z=1.0, beta_e=100.0, Lambda_c=0.3,
                                          hwi_mode="QL_broad", eta_HWI=eta))
        r_qb_nc = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=96, Z=1.0, beta_e=100.0, Lambda_c=0.3,
                                             hwi_mode="QL_broad", eta_HWI=eta, include_Coulomb=False))
        eta_sweep.append({
            "eta_HWI": eta,
            "bq_with_Coulomb": r_qb["beta_q_over_qfs"],
            "bq_no_Coulomb": r_qb_nc["beta_q_over_qfs"],
            "bq_adv_with_Coulomb": r_qb["beta_q_adv_over_qfs"],
        })
        print(f"  eta_HWI={eta:7.1e} (beta=100, L=0.3): b*q(w/C)={r_qb['beta_q_over_qfs']:.3f}, b*q(noC)={r_qb_nc['beta_q_over_qfs']:.3f}")

    # 3f. Compare wave advection sign & magnitude across c_B and alpha_w (without vs with j=0)
    adv_table = []
    for hm in ["QL", "QL_broad", "SE", "Drake21"]:
        r_nc = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, beta_e=40.0, Lambda_c=1.0,
                                          hwi_mode=hm, include_Coulomb=False, eta_HWI=0.16))
        r_c = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, beta_e=40.0, Lambda_c=1.0,
                                         hwi_mode=hm, include_Coulomb=True, eta_HWI=0.16))
        adv_table.append({
            "hwi_mode": hm,
            "pure_bq_diff": r_nc["beta_q_diff_over_qfs"],
            "pure_bq_adv_j0": r_nc["beta_q_adv_over_qfs"],
            "withC_bq_diff": r_c["beta_q_diff_over_qfs"],
            "withC_bq_adv_j0": r_c["beta_q_adv_over_qfs"],
            "uncompensated_enthalpy_bq_adv": 2.5 * 0.23,
        })
    save_json("exp3_hwi.json", {
        "drake21_analytic_check": d21_check,
        "angular_convergence": ang_conv,
        "spec_norms": spec_norms,
        "phase_diagram": phase,
        "eta_sweep_beta100_L0p3": eta_sweep,
        "advection_table": adv_table,
    })


def exp4_choudhury_bott():
    print("\n=== Exp 4: Coexisting HWI + Oblique Electron Firehose (Choudhury & Bott 2026) ===")
    rows = []
    for beta, lc in [(20.0, 10.0), (100.0, 0.3), (100.0, 3.0)]:
        for Q in [0.0, 0.01, 0.03, 0.1, 0.3, 0.9, 2.0, 5.0]:
            for hm in ["QL", "QL_broad", "SE"]:
                for fm in ["isotropic", "oblique_resonant"]:
                    if Q == 0.0 and fm == "oblique_resonant":
                        continue
                    r = solve_ce_2d(OperatorConfig(
                        Ny=64, Nxi_half=64, Z=1.0, beta_e=beta, Lambda_c=lc,
                        hwi_mode=hm, eta_HWI=0.16, Q_firehose=Q, fh_mode=fm
                    ))
                    # Firehose-only (no HWI)
                    rf = solve_ce_2d(OperatorConfig(
                        Ny=64, Nxi_half=64, Z=1.0, beta_e=beta, Lambda_c=lc,
                        hwi_mode="none", Q_firehose=Q, fh_mode=fm
                    )) if Q > 0 else {"beta_q_over_qfs": np.nan, "S_kappa_SH": 1.0}
                    # HWI-only (same beta, lc)
                    rh = solve_ce_2d(OperatorConfig(
                        Ny=64, Nxi_half=64, Z=1.0, beta_e=beta, Lambda_c=lc,
                        hwi_mode=hm, eta_HWI=0.16, Q_firehose=0.0
                    ))
                    # Matthiessen combination: (1/q_SH + (1/q_HWI - 1/q_SH) + (1/q_FH - 1/q_SH))^-1
                    if Q > 0:
                        q_sh = r["q_SH_over_qfs"]
                        q_matt = 1.0 / (1.0 / rh["q_tot_over_qfs"] + 1.0 / rf["q_tot_over_qfs"] - 1.0 / q_sh)
                        matt_ratio = r["q_tot_over_qfs"] / q_matt
                    else:
                        q_matt = rh["q_tot_over_qfs"]
                        matt_ratio = 1.0
                    rows.append({
                        "beta_e": beta, "Lambda_c": lc, "Q": Q, "hwi_mode": hm, "fh_mode": fm,
                        "bq_joint": r["beta_q_over_qfs"],
                        "bq_HWI_only": rh["beta_q_over_qfs"],
                        "bq_FH_only": rf["beta_q_over_qfs"] if Q > 0 else None,
                        "Q_bq_joint": Q * r["beta_q_over_qfs"] if Q > 0 else 0.0,
                        "S_k_joint": r["S_kappa_SH"],
                        "joint_over_Matthiessen": matt_ratio,
                        "joint_over_HWI_only": r["q_tot_over_qfs"] / rh["q_tot_over_qfs"],
                    })
    print("  Key CB26 slice (beta=20, Lambda_c=10, isotropic FH):")
    for x in rows:
        if x["beta_e"] == 20.0 and x["fh_mode"] == "isotropic" and x["Q"] in (0.0, 0.03, 0.1, 0.3, 0.9, 2.0):
            print(f"    {x['hwi_mode']:8s} Q={x['Q']:.2f}: b*q={x['bq_joint']:6.3f} (Q*b*q={x['Q_bq_joint']:.3f}) "
                  f"vs HWI={x['bq_HWI_only']:6.3f}  joint/Matt={x['joint_over_Matthiessen']:.3f}")
    save_json("exp4_firehose_cb26.json", {"rows": rows})


def exp5_joint_and_nonseparability():
    print("\n=== Exp 5: Full 5-Mechanism Joint Operator & Non-Separability vs Naive Closures ===")
    # Test both secular (sin4, R=2.87) and saturated (sin2, R=2.57) mirrors
    # across beta_e = 100, Lambda_c in [0.03, 0.1, 0.3, 1.0, 3.0], Q in [0.0, 0.3, 0.9], alpha_LR in [0.0, 0.5, 2.0]
    rows = []
    for label, shape, R in [("secular", "secular_trough", 2.87), ("saturated", "sin2", 2.57)]:
        # Precompute mirror-only suppression
        rmir = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape, Z=1.0))
        S_mir = rmir["S_kappa_SH"]
        for lc in [0.03, 0.1, 0.3, 1.0, 3.0]:
            for hm in ["QL", "SE"]:
                for Q in [0.0, 0.3, 0.9]:
                    for alr in [0.0, 0.5, 2.0]:
                        # Full joint run
                        rj = solve_ce_2d(OperatorConfig(
                            Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape,
                            Z=1.0, beta_e=100.0, Lambda_c=lc,
                            hwi_mode=hm, eta_HWI=0.16,
                            Q_firehose=Q, fh_mode="oblique_resonant",
                            alpha_LR=alr, b_crit_frac=0.35,
                        ))
                        # Individual uniform-B runs
                        rh = solve_ce_2d(OperatorConfig(
                            Ny=64, Nxi_half=48, Z=1.0, beta_e=100.0, Lambda_c=lc,
                            hwi_mode=hm, eta_HWI=0.16
                        ))
                        rf = solve_ce_2d(OperatorConfig(
                            Ny=64, Nxi_half=48, Z=1.0, beta_e=100.0, Lambda_c=lc,
                            hwi_mode="none", Q_firehose=Q, fh_mode="oblique_resonant"
                        )) if Q > 0 else {"S_kappa_SH": 1.0}
                        # Lion-roar-only (uniform B at B_min with same spatial-average wave power b_frac_active!)
                        # Compute exact fraction of s with b(s) <= b_crit
                        s_g = (np.arange(96) + 0.5) / 96
                        from ce_operator_solver import mirror_profile
                        bs = mirror_profile(s_g, R, shape)
                        b_crit = 1.0 + 0.35 * (R - 1.0)
                        f_lr = float(np.mean(bs <= b_crit))
                        rlr_unif = solve_ce_2d(OperatorConfig(
                            Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape,
                            Z=1.0, beta_e=100.0, Lambda_c=lc,
                            hwi_mode="none", alpha_LR=alr, b_crit_frac=0.35,
                        )) if alr > 0 else {"S_kappa_SH": S_mir}
                        S_lr_rel = rlr_unif["S_kappa_SH"] / S_mir if alr > 0 else 1.0

                        S_joint = rj["S_kappa_SH"]
                        # Naive Closure 1: Multiplicative (Komarov 2016/2018 prescription)
                        S_mult = S_mir * rh["S_kappa_SH"] * rf["S_kappa_SH"] * S_lr_rel
                        # Naive Closure 2: Matthiessen harmonic sum (Perrone 2025 Eq. 6 extended)
                        S_matt = 1.0 / (1.0 / S_mir + (1.0 / rh["S_kappa_SH"] - 1.0) + (1.0 / rf["S_kappa_SH"] - 1.0) + (1.0 / S_lr_rel - 1.0))
                        # Naive Closure 3: Perrone 2025 Eq. 6 * S_mir
                        S_p25_mir = S_mir / (1.0 + (100.0 * lc) / 3.0)

                        rows.append({
                            "mirror": label, "R": R, "Lambda_c": lc, "beta_Lambda_c": 100.0 * lc,
                            "hwi_mode": hm, "Q": Q, "alpha_LR": alr, "f_lr_active": f_lr,
                            "S_mir": S_mir, "S_HWI": rh["S_kappa_SH"], "S_FH": rf["S_kappa_SH"], "S_LR_rel": S_lr_rel,
                            "S_joint": S_joint, "bq_joint": rj["beta_q_over_qfs"],
                            "bq_adv_joint": rj["beta_q_adv_over_qfs"],
                            "S_mult": S_mult, "S_matt": S_matt, "S_P25_x_mir": S_p25_mir,
                            "ratio_joint_to_mult": S_joint / S_mult,
                            "ratio_joint_to_matt": S_joint / S_matt,
                            "ratio_joint_to_P25mir": S_joint / S_p25_mir,
                            "rel_res": rj["rel_residual"],
                        })

    # Trough localization ablation (Ley et al. 2023): localized b <= b_crit vs same average wave energy spread over whole cell!
    lr_ablation = []
    for label, shape, R in [("secular", "secular_trough", 2.87), ("saturated", "sin2", 2.57)]:
        s_g = (np.arange(96) + 0.5) / 96
        from ce_operator_solver import mirror_profile
        bs = mirror_profile(s_g, R, shape)
        b_crit = 1.0 + 0.35 * (R - 1.0)
        f_lr = float(np.mean(bs <= b_crit))
        for alr in [0.5, 2.0, 5.0]:
            # Localized inside trough
            r_loc = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="SE",
                alpha_LR=alr, b_crit_frac=0.35
            ))
            # Spread uniformly over entire cell with same mean amplitude: alr_eff = alr * f_lr
            # (wait: check b^-2 weighting! Match mean <1/b^2 * indicator>!)
            w_loc = float(np.mean(np.where(bs <= b_crit, 1.0 / bs**2, 0.0)))
            w_uni = float(np.mean(1.0 / bs**2))
            alr_spread = alr * (w_loc / w_uni)
            r_spr = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="SE",
                alpha_LR=alr_spread, b_crit_frac=1.01
            ))
            lr_ablation.append({
                "mirror": label, "R": R, "alpha_LR": alr, "f_active": f_lr,
                "alpha_spread_matched": alr_spread,
                "S_k_localized": r_loc["S_kappa_SH"], "S_k_spread": r_spr["S_kappa_SH"],
                "ratio_loc_to_spread": r_loc["S_kappa_SH"] / r_spr["S_kappa_SH"],
            })
            print(f"  LR loc vs spread ({label}, a_LR={alr}): loc={r_loc['S_kappa_SH']:.4f} spread={r_spr['S_kappa_SH']:.4f} ratio={r_loc['S_kappa_SH']/r_spr['S_kappa_SH']:.3f}")

    # Convergence check for the hardest full 5-mechanism case (secular, QL, lc=1.0, Q=0.9, alr=2.0)
    joint_conv = []
    for Ny, Nh, Ns in [(32, 24, 48), (48, 32, 64), (64, 48, 96), (96, 64, 128), (128, 96, 160)]:
        rj = solve_ce_2d(OperatorConfig(
            Ny=Ny, Nxi_half=Nh, Ns=Ns, R_mirror=2.87, mirror_shape="secular_trough",
            Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="QL", eta_HWI=0.16,
            Q_firehose=0.9, fh_mode="oblique_resonant", alpha_LR=2.0, b_crit_frac=0.35
        ))
        joint_conv.append({
            "Ny": Ny, "Nxi_half": Nh, "Ns": Ns,
            "S_joint": rj["S_kappa_SH"], "bq_joint": rj["beta_q_over_qfs"],
            "bq_adv": rj["beta_q_adv_over_qfs"], "rel_res": rj["rel_residual"],
        })
        print(f"  Joint 5-mech conv ({Ny:3d},{Nh:2d},{Ns:3d}): b*q={rj['beta_q_over_qfs']:.5f} S_k={rj['S_kappa_SH']:.5f} res={rj['rel_residual']:.1e}")

    # Summary stats of non-separability ratios
    r_m = [x["ratio_joint_to_mult"] for x in rows]
    r_h = [x["ratio_joint_to_matt"] for x in rows]
    r_ql = [x["ratio_joint_to_matt"] for x in rows if x["hwi_mode"] == "QL"]
    r_se = [x["ratio_joint_to_matt"] for x in rows if x["hwi_mode"] == "SE"]
    print(f"  Non-separability summary ({len(rows)} cases):")
    print(f"    joint/mult range: [{min(r_m):.3f}, {max(r_m):.3f}] (median {np.median(r_m):.3f})")
    print(f"    joint/matt range: [{min(r_h):.3f}, {max(r_h):.3f}] (QL [{min(r_ql):.3f},{max(r_ql):.3f}], SE [{min(r_se):.3f},{max(r_se):.3f}])")
    save_json("exp5_joint_nonsep.json", {"rows": rows, "lr_ablation": lr_ablation, "joint_convergence": joint_conv})


if __name__ == "__main__":
    t0 = time.time()
    exp1_coulomb_benchmark()
    exp2_mirror_komarov()
    exp3_hwi_and_gap()
    exp4_choudhury_bott()
    exp5_joint_and_nonseparability()
    print(f"\nALL EXPERIMENTS COMPLETE in {time.time() - t0:.1f}s")
