#!/usr/bin/env python3
"""Targeted follow-up checks closing every potential adversarial loophole:
  1. Optimal Delta_0 for B1g_mod_rcoskz, NearH_eps, diffuse crossing/chiral/nematic models.
  2. In-plane anisotropy of nematic Eg: d_xz (j||x) vs d_yz (j||y).
  3. Diffuse BC full 2D (Delta_V, Delta_H) check for VVH, HVV, VHV, HHV + SH constraint.
  4. Fine-bracket crossing-node asymptotic test (0.005 rad around nodes) at T/Tc = 0.005..0.10.
  5. Alpha-scale=1.55 (Roising Eq. 2) best-fit check for V_3b, H_3b, Mix_VVH, B1g_x_sinkz2.
  6. Zero-T offset (|delta_0| <= 0.004) sensitivity and Bonalde (2000) T/Tc in [0.20, 0.50] check.
  7. GL_8x8 verification of headline numbers (one step finer than GL_6x6) + exact p_eff ranges.
  8. Exact p-value / chi2_05 check for full 3-band d_a, d_b, d_g with strict 15% and relaxed 30% SH windows.
"""
import json
import math
import os
import time
import numpy as np
from nonlocal_sro import (
    KB_MEV_PER_K, build_fermi_surface, make_q_grid, make_gap_fn,
    eval_K0_exact, eval_K_matsubara, delta_lambda_exact_diff,
    penetration_depth_from_K, gap_temp_factor, _composite_gl, tb_ham, A_LAT, C_LAT, TB_PARAMS, RENORM_Z,
)
from scipy import stats
from scipy.optimize import brentq, minimize
from run_mixed_nodes import (
    TC, LAM0_EXP, DELTA_SH_EXP, load_landaeta, compute_dos_slope, eval_model_full, compute_stats
)

HERE = os.path.dirname(os.path.abspath(__file__))


def build_ultra_fine_cyl_for_asymp(gl=10):
    """Build cylindrical FS with 0.004-rad panel bracket around every node for T/Tc down to 0.005."""
    edges_th = [0.0, 0.004, 0.04, 0.25 * np.pi - 0.04, 0.25 * np.pi - 0.004,
                0.25 * np.pi, 0.25 * np.pi + 0.004, 0.25 * np.pi + 0.04,
                0.5 * np.pi - 0.04, 0.5 * np.pi - 0.004, 0.5 * np.pi]
    edges_kz = [0.0, 0.004, 0.04, 0.5 * np.pi - 0.04, 0.5 * np.pi - 0.004,
                0.5 * np.pi, 0.5 * np.pi + 0.004, 0.5 * np.pi + 0.04,
                np.pi - 0.04, np.pi - 0.004, np.pi]
    ths, wths = _composite_gl(edges_th, gl)
    kzs, wkz = _composite_gl(edges_kz, gl)
    wkz = wkz / np.pi
    # Circular single-band isotropic cylinder (exact analytical benchmark!)
    D0 = 0.5 * 3.53 * KB_MEV_PER_K * TC  # 0.2281 meV
    kappa0 = 1.92
    vF_iso = np.pi * D0 * (LAM0_EXP * 10.0) / kappa0
    TH, KZ = np.meshgrid(ths, kzs, indexing="ij")
    WTH, WKZ = np.meshgrid(wths, wkz, indexing="ij")
    th_f, kz_f = TH.ravel(), KZ.ravel()
    w_tot = (4.0 * WTH.ravel() / (2.0 * np.pi)) * WKZ.ravel()  # sums to 1
    wk = w_tot * 2.0 * np.cos(th_f) ** 2
    wk /= np.sum(wk)
    vy = vF_iso * np.sin(th_f)
    return th_f, kz_f, vy, wk, w_tot, D0, kappa0


def main():
    t0 = time.time()
    t_exp, y_exp = load_landaeta()
    ext = json.load(open(os.path.join(HERE, "data_extracted.json")))
    bon = np.array([(p["T_over_Tc"], p["dlambda_over_lam0"]) for p in ext["fig4_landaeta"]["bonalde_2000"]])
    t_bon, y_bon = bon[:, 0], bon[:, 1]

    fs6 = build_fermi_surface(kz_mode="3d", graded=True, gl_th=6, gl_kz=6)
    fs8 = build_fermi_surface(kz_mode="3d", graded=True, gl_th=8, gl_kz=8)
    qs, ws = make_q_grid(q_max=4000.0, n_q=140)
    qs8, ws8 = make_q_grid(q_max=8000.0, n_q=200)
    t_scan = np.array([0.04, 0.07, 0.10, 0.14, 0.17, 0.20, 0.24, 0.27, 0.30,
                       0.34, 0.37, 0.40, 0.44, 0.47, 0.50])

    out = {"t_scan": t_scan.tolist()}

    # 1. Optimal Delta_0 for B1g_mod_rcoskz, NearH_eps, and diffuse crossing/chiral/nematic models!
    print("=== 1. Optimal Delta_0 for B1g_mod_rcoskz & NearH_eps (specular, 3D) ===")
    mod_opt = {}
    for r in [0.0, 0.3, 0.5, 0.7, 0.85, 1.0, 1.5]:
        best = None
        for D in [0.24, 0.28, 0.35, 0.42, 0.52, 0.65, 0.80, 1.00, 1.25]:
            spec = {"kind": "b1g_plus_rcoskz", "gaps_meV": [D, D, D], "r_mod": r}
            dl, _, _, dsh, _ = eval_model_full(fs6, qs, ws, spec, t_scan, bc="specular")
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rec = {"D": D, "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                   "tight05": st["le050"]["chi2_tight"], "R14": st["R_010_040"], "p": st["p_004_030"], "D_SH": dsh}
            if best is None or rec["chi2_05"] < best["chi2_05"]:
                best = rec
        mod_opt[f"r={r}"] = best
        print(f"  B1g_mod r={r:4.2f}: best D={best['D']:4.2f}, chi2_05={best['chi2_05']:5.2f}, chi2_03={best['chi2_03']:5.2f}, "
              f"tight={best['tight05']:6.2f}, R14={best['R14']:.3f}, p={best['p']:.2f}, D_SH={best['D_SH']:.3f}")

    near_opt = {}
    for eps in [0.02, 0.05, 0.10, 0.15, 0.30, 0.50]:
        best = None
        for D in [0.28, 0.35, 0.45, 0.55, 0.70, 0.85, 1.05]:
            spec = {"kind": "near_node_b1g_kz", "gaps_meV": [D, D, D], "eps_z": eps}
            dl, _, _, dsh, _ = eval_model_full(fs6, qs, ws, spec, t_scan, bc="specular")
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rec = {"D": D, "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                   "R14": st["R_010_040"], "p": st["p_004_030"], "D_SH": dsh}
            if best is None or rec["chi2_05"] < best["chi2_05"]:
                best = rec
        near_opt[f"eps={eps}"] = best
        print(f"  NearH eps={eps:4.2f}: best D={best['D']:4.2f}, chi2_05={best['chi2_05']:5.2f}, chi2_03={best['chi2_03']:5.2f}, "
              f"R14={best['R14']:.3f}, p={best['p']:.2f}, D_SH={best['D_SH']:.3f}")
    out["b1g_mod_opt"] = mod_opt
    out["near_h_opt"] = near_opt

    # 2. Diffuse BC best-fits for crossing / chiral / nematic Eg (and d_yz anisotropy!)
    print("\n=== 2. Diffuse BC optimal D_0 for non-separable 3D models & Eg nematic d_xz vs d_yz ===")
    diff_3d = {}
    for label, kind in [("Eg_chiral", "s_plus_i_eg_chiral"), ("B1g_x_sinkz2", "b1g_times_sinkz2"),
                        ("B1g_x_coskz", "b1g_times_coskz"), ("B2g_bct", "b2g_bct_interlayer"),
                        ("Eg_nem_dxz", "eg_nematic_dxz")]:
        best = None
        for D in [0.26, 0.32, 0.38, 0.45, 0.55, 0.68, 0.85, 1.05]:
            spec = {"kind": kind, "gaps_meV": [D, D, D]}
            dl, _, _, dsh, _ = eval_model_full(fs6, qs, ws, spec, t_scan, bc="diffuse")
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rec = {"D": D, "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                   "tight05": st["le050"]["chi2_tight"], "R14": st["R_010_040"], "p": st["p_004_030"], "D_SH": dsh}
            if best is None or rec["chi2_05"] < best["chi2_05"]:
                best = rec
        diff_3d[label] = best
        print(f"  DIFF {label:14s}: best D={best['D']:4.2f}, chi2_05={best['chi2_05']:5.2f}, chi2_03={best['chi2_03']:5.2f}, "
              f"tight={best['tight05']:6.2f}, R14={best['R14']:.3f}, p={best['p']:.2f}, D_SH={best['D_SH']:.3f}")

    # d_yz (equivalently j||y for d_xz!): swap vx and vy in eval_model_full!
    fs6_swap = dict(fs6)
    fs6_swap["vx"], fs6_swap["vy"] = fs6["vy"], fs6["vx"]
    w_s = (fs6["weight_dos"] * fs6_swap["vx"] ** 2)
    fs6_swap["weight_k"] = w_s / np.sum(w_s)
    dyz_res = {}
    for bc in ("specular", "diffuse"):
        best = None
        for D in [0.35, 0.45, 0.55, 0.68, 0.85, 1.05]:
            spec = {"kind": "eg_nematic_dxz", "gaps_meV": [D, D, D]}
            dl, _, _, dsh, _ = eval_model_full(fs6_swap, qs, ws, spec, t_scan, bc=bc)
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rec = {"D": D, "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                   "R14": st["R_010_040"], "p": st["p_004_030"], "D_SH": dsh}
            if best is None or rec["chi2_05"] < best["chi2_05"]:
                best = rec
        dyz_res[bc] = best
        print(f"  {bc.upper():8s} Eg_nem_dyz (j||y): best D={best['D']:4.2f}, chi2_05={best['chi2_05']:5.2f}, "
              f"chi2_03={best['chi2_03']:5.2f}, R14={best['R14']:.3f}, p={best['p']:.2f}, D_SH={best['D_SH']:.3f}")
    out["diffuse_3d_opt"] = diff_3d
    out["eg_nem_dyz_opt"] = dyz_res

    # 3. Diffuse BC full 2D (dV, dH) check for VVH, HVV, VHV, HHV (SH-constrained!)
    print("\n=== 3. Diffuse BC 2D (dV, dH) check (all 6 mixed partitions) ===")
    diff_2d = {}
    d_list = [0.15, 0.18, 0.22, 0.26, 0.30, 0.35, 0.42]
    for pname, types in [("VVH", ["V", "V", "H_sin2"]), ("HVV", ["H_sin2", "V", "V"]),
                         ("VHV", ["V", "H_sin2", "V"]), ("HHV", ["H_sin2", "H_sin2", "V"]),
                         ("HVH", ["H_sin2", "V", "H_sin2"]), ("VHH", ["V", "H_sin2", "H_sin2"])]:
        # Sample coarse 4x4 + diagonal for speed (16+ points, exact self-consistent lambda_L)
        n_ok, n_ok_sh = 0, 0
        best_sh = None
        for dV in [0.18, 0.22, 0.26, 0.35]:
            for dH in [0.18, 0.22, 0.26, 0.35]:
                gaps = [dH if tp == "H_sin2" else dV for tp in types]
                spec = {"kind": "band_selective", "types": types, "gaps_meV": gaps}
                dl, _, _, dsh, _ = eval_model_full(fs6, qs, ws, spec, t_scan, bc="diffuse")
                st = compute_stats(t_scan, dl, t_exp, y_exp)
                c5 = st["le050"]["chi2_base"]
                if c5 <= 1.5:
                    n_ok += 1
                    if 0.174 <= dsh <= 0.234:
                        n_ok_sh += 1
                if 0.174 <= dsh <= 0.234 and (best_sh is None or c5 < best_sh["chi2_05"]):
                    best_sh = {"dV": dV, "dH": dH, "chi2_05": c5, "chi2_03": st["le030"]["chi2_base"],
                               "R14": st["R_010_040"], "p": st["p_004_030"], "D_SH": dsh}
        diff_2d[pname] = {"n_ok": n_ok, "n_ok_sh": n_ok_sh, "best_sh": best_sh}
        print(f"  DIFF {pname}: {n_ok:2d}/16 ok, {n_ok_sh:2d} +SH | best_sh={best_sh}")
    out["diffuse_2d_summary"] = diff_2d

    # 4. alpha_scale = 1.547 (Roising Eq. 2 convention) sensitivity for V_3b, H_3b, VVH, B1g_x_sinkz2
    print("\n=== 4. Nonlocal scale sensitivity (alpha_scale = 1.547, Roising Eq. 2 convention) ===")
    as155 = {}
    for label, spec_base in [
        ("V_3b", {"kind": "b1g_cos2th"}),
        ("H_3b_sin2", {"kind": "horiz_sinkz2"}),
        ("VVH", {"kind": "band_selective", "types": ["V", "V", "H_sin2"]}),
        ("B1g_x_sinkz2", {"kind": "b1g_times_sinkz2"}),
    ]:
        best = None
        for D in [0.18, 0.22, 0.26, 0.30, 0.35, 0.45, 0.55]:
            spec = dict(spec_base, gaps_meV=[D, D, D])
            dl, _, _, dsh, _ = eval_model_full(fs6, qs, ws, spec, t_scan, bc="specular", alpha_scale=1.547)
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rec = {"D": D, "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                   "R14": st["R_010_040"], "p": st["p_004_030"], "D_SH": dsh}
            if best is None or rec["chi2_05"] < best["chi2_05"]:
                best = rec
        as155[label] = best
        print(f"  AS155 {label:14s}: best D={best['D']:4.2f}, chi2_05={best['chi2_05']:5.2f}, chi2_03={best['chi2_03']:5.2f}, "
              f"R14={best['R14']:.3f}, p={best['p']:.2f}, D_SH={best['D_SH']:.3f}")
    out["alpha_scale_155_opt"] = as155

    # 5. Zero-T offset sensitivity (allow |delta_0| <= 0.004) & exact experimental p_eff windows
    print("\n=== 5. Zero-T baseline offset sensitivity & experimental p_eff windows ===")
    for lo, hi in [(0.045, 0.305), (0.075, 0.305), (0.095, 0.405), (0.12, 0.45)]:
        m = (t_exp >= lo) & (t_exp <= hi)
        p = np.polyfit(np.log(t_exp[m]), np.log(y_exp[m]), 1)[0]
        print(f"  Landaeta p_eff [{lo:.3f}, {hi:.3f}] (n={np.sum(m)}): {p:.3f}")
    # Also compute p_eff on Landaeta [0.05..0.45] with bootstrap/noise Monte Carlo (sigma=0.004)
    m_mc = (t_exp >= 0.045) & (t_exp <= 0.305)
    rng = np.random.default_rng(42)
    ps_mc = []
    for _ in range(2000):
        yy = y_exp[m_mc] + rng.normal(0.0, 0.004, size=np.sum(m_mc))
        if np.all(yy > 0):
            ps_mc.append(np.polyfit(np.log(t_exp[m_mc]), np.log(yy), 1)[0])
    print(f"  Landaeta p_eff [0.045, 0.305] MC(sig=0.004): {np.mean(ps_mc):.3f} +/- {np.std(ps_mc):.3f}")
    out["exp_peff_mc"] = {"mean": float(np.mean(ps_mc)), "std": float(np.std(ps_mc))}

    # Offset check (free |delta_0| <= 0.004) on key models at GL_8x8 (ALSO serves as GL_8x8 headline verification!)
    print("\n=== 6. GL_8x8 verification + free |delta_0|<=0.004 offset + Bonalde (0.20..0.50) ===")
    headline = [
        ("V_Roising", {"kind": "b1g_cos2th", "gaps_meV": [0.35, 0.35, 0.175]}, "specular"),
        ("V_eq_028", {"kind": "b1g_cos2th", "gaps_meV": [0.28, 0.28, 0.28]}, "specular"),
        ("H_eq_030", {"kind": "horiz_sinkz2", "gaps_meV": [0.30, 0.30, 0.30]}, "specular"),
        ("VVH_eq_026", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.26, 0.26, 0.26]}, "specular"),
        ("VVH_STM", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.175]}, "specular"),
        ("VVH_3Dbest", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.35, 0.26, 0.22]}, "specular"),
        ("VVH_3Dbest10", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.30, 0.26, 0.24]}, "specular"),
        ("HVH_best", {"kind": "band_selective", "types": ["H_sin2", "V", "H_sin2"], "gaps_meV": [0.22, 0.35, 0.22]}, "specular"),
        ("HVH_3Dbest", {"kind": "band_selective", "types": ["H_sin2", "V", "H_sin2"], "gaps_meV": [0.40, 0.26, 0.22]}, "specular"),
        ("VHH_3Dbest", {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": [0.26, 0.40, 0.20]}, "specular"),
        ("HVV_026_035", {"kind": "band_selective", "types": ["H_sin2", "V", "V"], "gaps_meV": [0.35, 0.26, 0.26]}, "specular"),
        ("VVX_B1g_070", {"kind": "band_selective", "types": ["V", "V", "VxH_cos"], "gaps_meV": [0.28, 0.24, 0.70]}, "specular"),
        ("VVX_B1g_055", {"kind": "band_selective", "types": ["V", "V", "VxH_cos"], "gaps_meV": [0.28, 0.26, 0.55]}, "specular"),
        ("VVX_B1g_040", {"kind": "band_selective", "types": ["V", "V", "VxH_cos"], "gaps_meV": [0.40, 0.26, 0.40]}, "specular"),
        ("XVX_B1g", {"kind": "band_selective", "types": ["VxH_cos", "V", "VxH_cos"], "gaps_meV": [0.75, 0.22, 0.85]}, "specular"),
        ("XXX_B1g_060", {"kind": "b1g_times_coskz", "gaps_meV": [0.60, 0.60, 0.60]}, "specular"),
        ("XXX_B1g_3Dbest", {"kind": "b1g_times_coskz", "gaps_meV": [0.75, 0.45, 0.85]}, "specular"),
        ("Eg_chiral_045", {"kind": "s_plus_i_eg_chiral", "gaps_meV": [0.45, 0.45, 0.45]}, "specular"),
        ("VxH_055", {"kind": "b1g_times_sinkz2", "gaps_meV": [0.55, 0.55, 0.55]}, "specular"),
        ("DIFF_VVH_0228", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.228, 0.228, 0.228]}, "diffuse"),
        ("DIFF_HVH_2D", {"kind": "band_selective", "types": ["H_sin2", "V", "H_sin2"], "gaps_meV": [0.22, 0.26, 0.22]}, "diffuse"),
        ("DIFF_VHH_2D", {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": [0.35, 0.22, 0.22]}, "diffuse"),
        ("DIFF_VHH_3D", {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": [0.22, 0.28, 0.22]}, "diffuse"),
        ("DIFF_HVV_3D", {"kind": "band_selective", "types": ["H_sin2", "V", "V"], "gaps_meV": [0.35, 0.26, 0.15]}, "diffuse"),
        ("DIFF_VVX_045", {"kind": "band_selective", "types": ["V", "V", "VxH_cos"], "gaps_meV": [0.20, 0.24, 0.45]}, "diffuse"),
        ("DIFF_V_0228", {"kind": "b1g_cos2th", "gaps_meV": [0.228, 0.228, 0.228]}, "diffuse"),
        ("DIFF_H_026", {"kind": "horiz_sinkz2", "gaps_meV": [0.26, 0.26, 0.26]}, "diffuse"),
    ]
    hl_out = {}
    m5 = t_exp <= 0.505
    te5, ye5 = t_exp[m5], y_exp[m5]
    n5 = len(te5)
    s1_5 = np.sqrt(0.005 ** 2 + (0.05 * ye5) ** 2)
    idx_5 = np.arange(n5)
    inv_corr5 = np.linalg.inv((0.005 ** 2) * np.eye(n5) + np.outer(0.05 * ye5, 0.05 * ye5))
    inv_corr_ar03 = np.linalg.inv(
        (0.005 ** 2) * (0.3 ** np.abs(idx_5[:, None] - idx_5[None, :])) + np.outer(0.05 * ye5, 0.05 * ye5)
    )
    inv_ar03 = np.linalg.inv(np.outer(s1_5, s1_5) * (0.3 ** np.abs(idx_5[:, None] - idx_5[None, :])))
    inv_ar05 = np.linalg.inv(np.outer(s1_5, s1_5) * (0.5 ** np.abs(idx_5[:, None] - idx_5[None, :])))
    for label, spec, bc in headline:
        dl, lamL, lrat, dsh, _ = eval_model_full(fs8, qs8, ws8, spec, t_scan, bc=bc, n_mats_factor=12.0)
        st = compute_stats(t_scan, dl, t_exp, y_exp)
        # Offset check, correlated-error checks, and residual diagnostics on T/Tc <= 0.50
        ym = np.interp(te5, t_scan, dl)
        res = ym - ye5
        w = 1.0 / (s1_5 ** 2)
        d0_opt = float(np.clip(np.sum(w * (ye5 - ym)) / np.sum(w), -0.004, 0.004))
        chi2_off = float(np.sum(((ym + d0_opt - ye5) / s1_5) ** 2) / n5)
        chi2_dof3 = float(np.sum((res / s1_5) ** 2) / (n5 - 3))
        chi2_corr = float(res @ inv_corr5 @ res / n5)
        chi2_corr_ar03 = float(res @ inv_corr_ar03 @ res / n5)
        chi2_ar03 = float(res @ inv_ar03 @ res / n5)
        chi2_ar05 = float(res @ inv_ar05 @ res / n5)
        a_p = float(np.sum((ym / 0.005) ** 2) + 1.0 / (0.05 ** 2))
        b_p = float(np.sum(ym * (ye5 - ym) / (0.005 ** 2)))
        dlam_opt = float(b_p / a_p)
        chi2_prof = float((np.sum(((1.0 + dlam_opt) * ym - ye5) ** 2 / (0.005 ** 2)) + (dlam_opt / 0.05) ** 2) / n5)
        z = res / s1_5
        dw = float(np.sum(np.diff(z) ** 2) / np.sum(z ** 2))
        lag1 = float(np.corrcoef(z[:-1], z[1:])[0, 1])
        signs = np.sign(z)
        n_runs = int(1 + np.sum(signs[1:] != signs[:-1]))
        # Exact chi^2 p-values (N=20 and N-3=17) and exact Wald-Wolfowitz one-sided runs p-value
        p_ind_20 = float(stats.chi2.sf(st["le050"]["chi2_base"] * n5, n5))
        p_ind_17 = float(stats.chi2.sf(st["le050"]["chi2_base"] * n5, n5 - 3))
        p_corr_20 = float(stats.chi2.sf(chi2_corr * n5, n5))
        p_corr_17 = float(stats.chi2.sf(chi2_corr * n5, n5 - 3))
        n_pos = int(np.sum(z > 0))
        n_neg = int(np.sum(z <= 0))
        tot_w = math.comb(n_pos + n_neg, n_pos)
        p_runs = 0.0
        for rr in range(2, n_runs + 1):
            if rr % 2 == 0:
                kk = rr // 2
                ways = 2 * math.comb(n_pos - 1, kk - 1) * math.comb(n_neg - 1, kk - 1) if kk <= min(n_pos, n_neg) else 0
            else:
                kk = (rr - 1) // 2
                w1 = math.comb(n_pos - 1, kk) * math.comb(n_neg - 1, kk - 1) if (kk + 1 <= n_pos and kk <= n_neg) else 0
                w2 = math.comb(n_pos - 1, kk - 1) * math.comb(n_neg - 1, kk) if (kk <= n_pos and kk + 1 <= n_neg) else 0
                ways = w1 + w2
            p_runs += ways / tot_w
        # Joint profiling over common 5% scale AND bounded zero-T offset |d0| <= 0.004 (against sigma_stat=0.005)
        opt_po = minimize(
            lambda x: (np.sum(((1.0 + x[0]) * ym + x[1] - ye5) ** 2 / (0.005 ** 2)) + (x[0] / 0.05) ** 2) / n5,
            [0.0, 0.0], bounds=[(-0.5, 0.5), (-0.004, 0.004)], method="L-BFGS-B",
        )
        chi2_prof_off = float(opt_po.fun)
        # Bonalde check on T/Tc in [0.20, 0.50]
        mb = (t_bon >= 0.20) & (t_bon <= 0.50)
        yb_m = np.interp(t_bon[mb], t_scan, dl)
        bon_rms = float(np.sqrt(np.mean((yb_m - y_bon[mb]) ** 2)))
        hl_out[label] = {
            "bc": bc, "lamL_nm": lamL, "lrat": lrat, "D_SH": dsh,
            "chi2_05": st["le050"]["chi2_base"], "chi2_05_dof3": chi2_dof3,
            "p_ind_20": p_ind_20, "p_ind_17": p_ind_17,
            "chi2_05_off": chi2_off, "d0_opt": d0_opt,
            "chi2_05_corr": chi2_corr, "p_corr_20": p_corr_20, "p_corr_17": p_corr_17,
            "chi2_05_prof": chi2_prof, "dlam_opt": dlam_opt,
            "chi2_05_prof_off": chi2_prof_off, "prof_off_dlam": float(opt_po.x[0]), "prof_off_d0": float(opt_po.x[1]),
            "chi2_05_corr_ar03": chi2_corr_ar03, "chi2_05_ar03": chi2_ar03, "chi2_05_ar05": chi2_ar05,
            "resid_dw": dw, "resid_lag1": lag1, "resid_runs": n_runs, "p_runs_le": float(p_runs),
            "chi2_03": st["le030"]["chi2_base"], "tight05": st["le050"]["chi2_tight"],
            "R_010_040": st["R_010_040"], "p_004_030": st["p_004_030"], "bonalde_rms_02_05": bon_rms,
            "dl_scan": dl.tolist(),
        }
        print(f"  {label:14s}: lamL={lamL:6.2f} chi2_05={st['le050']['chi2_base']:5.2f} (dof17={chi2_dof3:5.2f}, p17={p_ind_17:.3f}, corr={chi2_corr:5.2f}, prof+off={chi2_prof_off:5.2f}) "
              f"DW={dw:4.2f} r1={lag1:+.2f} runs={n_runs:2d}(p={p_runs:.4f}) D_SH={dsh:.3f}")
    out["headline_gl8x8"] = hl_out

    # Empirical residual whiteness check of digitized Landaeta data around smooth polynomials in (T/Tc)^2
    emp_white = {}
    t2_5 = te5 ** 2
    for deg, lbl in [(1, "linear_in_T2"), (2, "quadratic_in_T2")]:
        ym_p = np.polyval(np.polyfit(t2_5, ye5, deg), t2_5)
        rp = ym_p - ye5
        zp = rp / s1_5
        emp_white[lbl] = {
            "chi2_05": float(np.sum(zp ** 2) / n5),
            "chi2_05_corr": float(rp @ inv_corr5 @ rp / n5),
            "resid_dw": float(np.sum(np.diff(zp) ** 2) / np.sum(zp ** 2)),
            "resid_lag1": float(np.corrcoef(zp[:-1], zp[1:])[0, 1]),
            "resid_runs": int(1 + np.sum(np.sign(zp)[1:] != np.sign(zp)[:-1])),
        }
    out["empirical_data_whiteness"] = emp_white
    print(f"  Empirical quad-in-T2 residuals: chi2/N={emp_white['quadratic_in_T2']['chi2_05']:.3f}, "
          f"corr/N={emp_white['quadratic_in_T2']['chi2_05_corr']:.3f}, DW={emp_white['quadratic_in_T2']['resid_dw']:.2f}, "
          f"lag1={emp_white['quadratic_in_T2']['resid_lag1']:+.2f}, runs={emp_white['quadratic_in_T2']['resid_runs']}/20")

    # Direct evaluation at exact experimental temperatures (no t_scan interpolation) for key specular models
    print("\n=== 6b. Direct evaluation at exact t_exp vs 15-pt grid (GL_8x8, specular) ===")
    dir_check = {}
    for label, spec in [
        ("VVH_3Dbest10", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.30, 0.26, 0.24]}),
        ("HVH_3Dbest", {"kind": "band_selective", "types": ["H_sin2", "V", "H_sin2"], "gaps_meV": [0.40, 0.26, 0.22]}),
        ("VHH_3Dbest", {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": [0.26, 0.40, 0.20]}),
        ("VVX_B1g_070", {"kind": "band_selective", "types": ["V", "V", "VxH_cos"], "gaps_meV": [0.28, 0.24, 0.70]}),
    ]:
        dl_dir, _, _, _, _ = eval_model_full(fs8, qs8, ws8, spec, te5, bc="specular", n_mats_factor=12.0)
        res_d = dl_dir - ye5
        c_ind_d = float(np.sum((res_d / s1_5) ** 2) / n5)
        c_corr_d = float(res_d @ inv_corr5 @ res_d / n5)
        dir_check[label] = {
            "chi2_05_direct": c_ind_d,
            "chi2_05_grid": hl_out[label]["chi2_05"],
            "diff_ind": c_ind_d - hl_out[label]["chi2_05"],
            "chi2_05_corr_direct": c_corr_d,
            "chi2_05_corr_grid": hl_out[label]["chi2_05_corr"],
            "diff_corr": c_corr_d - hl_out[label]["chi2_05_corr"],
        }
        print(f"  {label:14s}: ind direct={c_ind_d:.4f} vs grid={hl_out[label]['chi2_05']:.4f} (diff={c_ind_d - hl_out[label]['chi2_05']:+.4f}) | "
              f"corr direct={c_corr_d:.4f} vs grid={hl_out[label]['chi2_05_corr']:.4f}")
    out["direct_vs_grid_gl8x8"] = dir_check

    # Continuous upper-SH-boundary check for specular VHH (solving Delta_gamma continuously for D_SH = 0.234 meV,
    # including extending Delta_beta up to 0.85 meV to confirm the floor is not a grid or box-edge artifact)
    print("\n=== 6c. Specular VHH continuous upper-SH boundary check (D_SH = 0.234 meV, db up to 0.85 meV) ===")
    g_a_vhh = np.abs(np.cos(2.0 * fs6["theta"][fs6["band_id"] == 0]))
    g_b_vhh = np.abs(np.sin(0.5 * fs6["kz"][fs6["band_id"] == 1]))
    g_g_vhh = np.abs(np.sin(0.5 * fs6["kz"][fs6["band_id"] == 2]))
    def _dsh_vhh(da, db, dg):
        d0 = np.empty(len(fs6["theta"]))
        d0[fs6["band_id"] == 0] = da * g_a_vhh
        d0[fs6["band_id"] == 1] = db * g_b_vhh
        d0[fs6["band_id"] == 2] = dg * g_g_vhh
        return compute_dos_slope(fs6, d0)[0]
    vhh_cont_rows = []
    for da in [0.18, 0.22, 0.24, 0.26, 0.30]:
        for db in [0.35, 0.40, 0.50, 0.65, 0.85]:
            if _dsh_vhh(da, db, 0.05) > 0.234 or _dsh_vhh(da, db, 0.40) < 0.234:
                continue
            dg = float(brentq(lambda x: _dsh_vhh(da, db, x) - 0.234, 0.05, 0.40, xtol=1e-5))
            spec_v = {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": [da, db, dg]}
            dl_v, lamL_v, _, dsh_v, _ = eval_model_full(fs6, qs, ws, spec_v, t_scan, bc="specular")
            rv = np.interp(te5, t_scan, dl_v) - ye5
            ci = float(np.sum((rv / s1_5) ** 2) / n5)
            cc = float(rv @ inv_corr5 @ rv / n5)
            vhh_cont_rows.append({
                "gaps": [da, db, dg], "lamL_nm": lamL_v, "D_SH": dsh_v,
                "chi2_05": ci, "chi2_05_dof3": ci * n5 / (n5 - 3), "chi2_05_corr": cc,
            })
    best_vhh_cont = min(vhh_cont_rows, key=lambda r: r["chi2_05"])
    best_vhh_cont_corr = min(vhh_cont_rows, key=lambda r: r["chi2_05_corr"])
    # Verify continuous best point at GL_8x8
    spec_vc = {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": best_vhh_cont["gaps"]}
    dl_vc8, lamL_vc8, _, dsh_vc8, _ = eval_model_full(fs8, qs8, ws8, spec_vc, t_scan, bc="specular", n_mats_factor=12.0)
    rvc8 = np.interp(te5, t_scan, dl_vc8) - ye5
    ci8 = float(np.sum((rvc8 / s1_5) ** 2) / n5)
    cc8 = float(rvc8 @ inv_corr5 @ rvc8 / n5)
    print(f"  Continuous VHH best ind  (GL_6x6): gaps={best_vhh_cont['gaps']}, chi2/N={best_vhh_cont['chi2_05']:.4f}, dof17={best_vhh_cont['chi2_05_dof3']:.4f}, corr/N={best_vhh_cont['chi2_05_corr']:.4f}")
    print(f"  Continuous VHH best ind  (GL_8x8): gaps={best_vhh_cont['gaps']}, chi2/N={ci8:.4f}, dof17={ci8*n5/(n5-3):.4f}, corr/N={cc8:.4f}, D_SH={dsh_vc8:.4f}")
    print(f"  Continuous VHH best corr (GL_6x6): gaps={best_vhh_cont_corr['gaps']}, corr/N={best_vhh_cont_corr['chi2_05_corr']:.4f}, chi2/N={best_vhh_cont_corr['chi2_05']:.4f}")
    out["vhh_continuous_sh_boundary"] = {
        "rows": vhh_cont_rows,
        "best_ind_gl6x6": best_vhh_cont,
        "best_corr_gl6x6": best_vhh_cont_corr,
        "best_ind_gl8x8": {
            "gaps": best_vhh_cont["gaps"], "lamL_nm": lamL_vc8, "D_SH": dsh_vc8,
            "chi2_05": ci8, "chi2_05_dof3": ci8 * n5 / (n5 - 3), "chi2_05_corr": cc8,
        },
    }

    # 7. Ultra-fine crossing-node double-log asymptotic test (T/Tc = 0.005..0.10)
    print("\n=== 7. Ultra-fine asymptotic check vs exact analytical prefactors (circular cylinder) ===")
    th_f, kz_f, vy_f, wk_f, _, D0, kappa0 = build_ultra_fine_cyl_for_asymp(gl=10)
    qs_a, ws_a = make_q_grid(q_max=40000.0, n_q=260)
    t_asy = np.array([0.005, 0.01, 0.02, 0.04, 0.08, 0.15])
    # Exact analytic prefactors (without subleading O(1) constants):
    # V: (pi*sqrt(2)/3) * kappa0 * (kBT/D0)^2
    # H: (4/3) * kappa0 * (kBT/D0)^2 * ln(D0/(kappa0 kBT))
    # VxH: (8/(3*pi)) * kappa0 * (kBT/D0)^2 * ln(D0/kBT) * ln(D0/(kappa0 kBT))
    asy = {"ts": t_asy.tolist(), "V": [], "H": [], "VxH": [], "V_diff": [], "H_diff": [], "VxH_diff": []}
    for name, d_arr in [("V", D0 * np.abs(np.cos(2.0 * th_f))),
                        ("H", D0 * np.abs(np.sin(0.5 * kz_f))),
                        ("VxH", D0 * np.abs(np.cos(2.0 * th_f) * np.sin(0.5 * kz_f)))]:
        K0 = eval_K0_exact(qs_a, d_arr, vy_f, wk_f, lam0_nm=LAM0_EXP)
        # Note: compare against K0=1 analytic formula (pure KL/KS asymptotic without T=0 Pippard shift!)
        for t in t_asy:
            KT = eval_K_matsubara(qs_a, t * TC, d_arr * gap_temp_factor(t), vy_f, wk_f,
                                  lam0_nm=LAM0_EXP, n_mats_min=80, n_mats_factor=12.0)
            dK = KT - K0
            dl_s = float((2.0 / np.pi) * np.sum(ws_a * (-dK) / ((qs_a ** 2 + 1.0) * (qs_a ** 2 + 1.0 + dK))))
            dl_d = delta_lambda_exact_diff(qs_a, ws_a, 1.0 + dK, np.ones_like(qs_a), bc="diffuse")
            asy[name].append(dl_s)
            asy[name + "_diff"].append(dl_d)
    print(f"  {'T/Tc':6s} | {'V/KL':6s} {'V d/s':6s} | {'H/KS_ln':7s} {'H d/s':6s} | {'VxH/dl':7s} {'X d/s':6s} | {'VxH/H':6s}")
    for i, t in enumerate(t_asy):
        kBT_D = (KB_MEV_PER_K * t * TC) / D0
        v_an = (np.pi * np.sqrt(2.0) / 3.0) * kappa0 * kBT_D ** 2
        h_an = (4.0 / 3.0) * kappa0 * kBT_D ** 2 * np.log(1.0 / (kappa0 * kBT_D))
        x_an = (8.0 / (3.0 * np.pi)) * kappa0 * kBT_D ** 2 * np.log(1.0 / kBT_D) * np.log(1.0 / (kappa0 * kBT_D))
        vs, vd = asy["V"][i], asy["V_diff"][i]
        hs, hd = asy["H"][i], asy["H_diff"][i]
        xs, xd = asy["VxH"][i], asy["VxH_diff"][i]
        print(f"  {t:6.3f} | {vs/v_an:6.4f} {vd/vs:6.4f} | {hs/h_an:7.4f} {hd/hs:6.4f} | {xs/x_an:7.4f} {xd/xs:6.4f} | {xs/hs:6.3f}")
    out["ultrafine_asymptotics"] = asy

    # Save
    out_path = os.path.join(HERE, "followup_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
