"""
Master reproducible computation script for PC-002649:
  "Implications of local 3D kinetic X-line properties for global 3D MHD reconnection topologies"

Reproduces all exact topology verifications, limiting-case tests, Theorem 0-3
analytical vs. numerical proofs, 4-model parameter sweeps across IMF clock angle,
dipole tilt, kinetic scale ratio R_MP/d_i, magnetosheath beta, and solar-wind
IMF rotation histories, plus 4-level convergence tables (including one level
beyond the reported baseline) and publication-grade summary figures.

Exact reproduction command (<= 2 CPU cores):
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \\
        python3 run_study.py
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import sys
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from magnetopause_model import (
    ParaboloidMagnetopause, _B_global_xyz_jit, _GL_T, _GL_WT, R_E_M
)
from kinetic_coupling import (
    solve_all_static_models,
    compute_theorem1_shutdown_threshold,
    evaluate_curve_exact,
    curve_subsolar_rms_distance,
    curve_sym_rms_distance,
    unconstrained_dp_zigzag_demo,
    precompute_clock_table,
    resample_clock_table,
    run_dynamic_spreading_from_table,
    precompute_2d_pde_table,
    run_dynamic_spreading_2d_pde_from_table,
    theorem2_jump_threshold,
    theorem3_step_flux_ratio,
    theorem3b_asymmetric_step_flux_ratio,
)

OUT_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


def save_json(name, obj):
    path = OUT_DIR / name
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"  [saved] {path}")


def main():
    t_start = time.time()
    mp = ParaboloidMagnetopause()
    print(f"=== PC-002649 MASTER STUDY START (init {time.time()-t_start:.2f}s) ===")

    # =========================================================================
    # PART 1: Exact div(B)=0 Topology, 3D Magnetic Nulls & 4-Domain Separators
    # =========================================================================
    print("\n--- PART 1: Exact div(B)=0, 3D Nulls & 4-Domain Separators ---")
    t1 = time.time()
    psi_chk = np.deg2rad(15.0)
    B_chk = np.array([0.0, 3.5, -3.5])
    eps = 1e-5
    div_checks = []
    for dv_off in [-0.5, -mp.delta_v, 0.0, 0.5 * mp.delta_v, mp.delta_v, 0.5]:
        vt = mp.v_MP + dv_off
        x0, y0, z0 = mp.par_to_xyz(1.6, vt, 0.7)
        ps = np.array([
            [x0 + eps, y0, z0], [x0 - eps, y0, z0],
            [x0, y0 + eps, z0], [x0, y0 - eps, z0],
            [x0, y0, z0 + eps], [x0, y0, z0 - eps], [x0, y0, z0],
        ])
        Bs = mp.B_global_solenoidal(ps, psi_chk, B_chk)
        divB = float((Bs[0, 0] - Bs[1, 0] + Bs[2, 1] - Bs[3, 1] + Bs[4, 2] - Bs[5, 2]) / (2.0 * eps))
        bmag = float(np.linalg.norm(Bs[6]))
        div_checks.append({
            "v_minus_vMP": round(float(dv_off), 4),
            "B_mag_nT": round(bmag, 3),
            "norm_divB": float(abs(divB) / (bmag / 0.3)),
        })

    # Verify JIT table accuracy vs exact Bessel evaluation
    u_t = np.linspace(0.2, 3.0 * mp.v_MP, 20)
    v_t = np.full_like(u_t, mp.v_MP + 0.5 * mp.delta_v)
    phi_t = np.linspace(0.1, 2.5, 20)
    x_t, y_t, z_t = mp.par_to_xyz(u_t, v_t, phi_t)
    pts_t = np.stack([x_t, y_t, z_t], axis=-1)
    B_ex = mp.B_global_solenoidal(pts_t, psi_chk, B_chk)
    B_jit = np.array([
        _B_global_xyz_jit(
            p[0], p[1], p[2], np.sin(psi_chk), np.cos(psi_chk),
            B_chk[0], B_chk[1], B_chk[2], mp.x_f, mp.v_MP, mp.B_E, mp.C_KF, mp.alpha_pen, mp.delta_v,
            mp._u0, mp._v0, mp._du, mp._dv,
            mp._tab_Bu0, mp._tab_Bv0, mp._tab_Bu1, mp._tab_Bv1, mp._tab_Bp1, _GL_T, _GL_WT
        )
        for p in pts_t
    ])
    jit_rel_err = float(np.max(np.linalg.norm(B_ex - B_jit, axis=-1) / np.linalg.norm(B_ex, axis=-1)))

    # Locate exact 3D magnetic null points across representative IMF orientations
    null_catalog = {}
    for clk in [180.0, 150.0, 90.0, 60.0, 45.0, 30.0, 0.0]:
        th = np.deg2rad(clk)
        B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
        ns = mp.find_3d_nulls(0.0, B_imf)
        null_catalog[f"{clk:.0f}"] = [
            {
                "type": n["type"],
                "pos_RE": [round(float(c), 4) for c in n["pos"]],
                "B_res_nT": float(n["B_res"]),
                "divB_trace": float(n["divB"]),
                "eigs_real": [round(float(np.real(e)), 3) for e in n["eigs"]],
            }
            for n in ns
        ]

    # Extract exact 4-domain MHD topological separators for psi=0 and psi=15
    sep_cache = {}
    sep_summary = []
    for psi_deg in [0.0, 15.0]:
        psi = np.deg2rad(psi_deg)
        for clk in [180.0, 135.0, 90.0, 45.0, 15.0]:
            th = np.deg2rad(clk)
            B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
            sep = mp.extract_mhd_separator(psi, B_imf, n_slices=21, lim_RE=10.5, ds=0.16, grid_levels=(19, 9, 9, 9))
            sep_cache[(psi_deg, clk)] = sep
            pts = sep["points"]
            L_sep = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=-1))) if len(pts) > 1 else 0.0
            ev_sep = evaluate_curve_exact(mp, pts, psi, B_imf, n_sub=2)
            # Check exact 4-domain neighborhood in a local 11x11 (w, v) cross-sectional patch around the central vertex
            if len(pts) > 0:
                idx_c = int(np.argmin(pts[:, 1] ** 2 + pts[:, 2] ** 2))
                mid = pts[idx_c]
            else:
                mid = np.zeros(3)
            doms_mid = []
            if len(pts) >= 3:
                u_m, v_m, p_m = mp.xyz_to_par(mid[0], mid[1], mid[2])
                ws_loc = np.linspace(-0.45, 0.45, 11)
                vs_loc = np.linspace(v_m - 2.0 * mp.delta_v, v_m + 2.0 * mp.delta_v, 11)
                WW, VV = np.meshgrid(ws_loc, vs_loc, indexing="ij")
                if sep["slice_axis"] == "y":
                    YY = np.full_like(WW, mid[1])
                    ZZ = mid[2] + WW
                else:
                    YY = mid[1] + WW
                    ZZ = np.full_like(WW, mid[2])
                UU = np.sqrt(YY ** 2 + ZZ ** 2) / VV
                XX = mp.x_f + 0.5 * (VV ** 2 - UU ** 2)
                patch = np.stack([XX.ravel(), YY.ravel(), ZZ.ravel()], axis=-1)
                doms_mid = sorted(set(mp.classify_fieldlines(patch, psi, B_imf, ds=0.16, nmax=400).tolist()))
            sep_summary.append({
                "psi_deg": psi_deg, "clock_deg": clk,
                "n_points": sep["n_points"], "n_4dom_cells": sep["n_4domain_vertices"],
                "domains_at_mid": doms_mid,
                "L_sep_RE": round(L_sep, 3),
                "mid_RE": [round(float(c), 3) for c in mid],
                "max_cell_err_RE": round(sep["max_cell_err_RE"], 4),
                "phi_sep_static_kV": round(ev_sep["phi_static_kV"], 2),
                "phi_sep_coupled_kV": round(ev_sep["phi_coupled_kV"], 2),
                "L_sep_active_RE": round(ev_sep["L_active_RE"], 2),
            })
            print(f"  Sep psi={psi_deg:4.1f} clk={clk:5.1f}: L={L_sep:5.2f} R_E, 4dom_mid={doms_mid}, err={sep['max_cell_err_RE']:.4f}, Phi_stat={ev_sep['phi_static_kV']:5.1f}, Phi_cpl={ev_sep['phi_coupled_kV']:5.1f} kV")

    part1 = {
        "cf_rel_err_m0": mp.cf_err0,
        "cf_rel_err_m1": mp.cf_err1,
        "jit_table_max_rel_err": jit_rel_err,
        "divB_checks": div_checks,
        "nulls_psi0": null_catalog,
        "separators": sep_summary,
        "elapsed_s": round(time.time() - t1, 2),
    }
    save_json("part1_topology.json", part1)

    # =========================================================================
    # PART 2: Exact Limiting-Case Tests & Theorem 0 Variational Pathology Demo
    # =========================================================================
    print("\n--- PART 2: Limiting-Case Suite & Theorem 0 Demo ---")
    t2 = time.time()

    # Limit 1: Pure southward (180 deg), zero tilt -> equatorial subsolar X-line (z = 0)
    B_south = np.array([0.0, 0.0, -5.0])
    res_south = solve_all_static_models(mp, 0.0, B_south, ny=101, nz=101, n_ang=180, n_seed=101, ds_str=0.12)
    z_rms_south = float(np.sqrt(np.mean(res_south["pts_M3_coupled"][:, 2] ** 2)))
    d_sep_south = curve_subsolar_rms_distance(sep_cache[(0.0, 180.0)]["points"], res_south["pts_M3_coupled"])

    # Limit 2: ell_supp = 0, gates disabled -> M3 identically matches M2 (Michotte de Welle 2025)
    B_90 = np.array([0.0, 5.0, 0.0])
    res_lim2 = solve_all_static_models(mp, 0.0, B_90, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15, ell_supp=0.0)
    ev_lim2_m2 = evaluate_curve_exact(mp, res_lim2["pts_M2_static"], 0.0, B_90, use_dia=False, use_shear=False, ell_supp=0.0)
    lim2_rel_diff = abs(ev_lim2_m2["phi_coupled_kV"] - res_lim2["eval_M2"]["phi_static_kV"]) / max(res_lim2["eval_M2"]["phi_static_kV"], 1e-12)

    # Limit 3: Exact Huang-Liu (2020) Eq. (1) uniform-segment check: R/R* = (1 - L_supp/L)_+
    # Test on equatorial segment of variable length L along y at pure southward IMF where d_i ~ const!
    hl_checks = []
    # Exact analytic test using a flat synthetic constant-property evaluation of the Huang-Liu rule
    for L_over_di in [5.0, 9.9, 10.0, 15.0, 20.0, 40.0, 100.0]:
        # Evaluate on small subsolar equatorial arc where E & d_i vary by < 0.05%
        di_nose_RE = float(res_south["eval_M3"]["di_arr_RE"][len(res_south["eval_M3"]["di_arr_RE"]) // 2])
        half_y = 0.5 * L_over_di * di_nose_RE
        ys_hl = np.linspace(-half_y, half_y, 201)
        xs_hl = mp.R_MP - 0.5 * (ys_hl ** 2) / mp.R_MP
        pts_hl = np.stack([xs_hl, ys_hl, np.zeros_like(ys_hl)], axis=-1)
        ev_hl = evaluate_curve_exact(mp, pts_hl, 0.0, B_south, use_dia=False, use_shear=False, ell_supp=10.0, n_sub=1)
        ratio_num = ev_hl["phi_coupled_kV"] / max(ev_hl["phi_static_kV"], 1e-12)
        ratio_ana = max(0.0, 1.0 - 10.0 / (ev_hl["L_total_RE"] / di_nose_RE))
        hl_checks.append({
            "L_over_di": L_over_di,
            "num_ratio": round(ratio_num, 6),
            "huang_liu_eq1": round(ratio_ana, 6),
            "abs_err": float(abs(ratio_num - ratio_ana)),
        })

    # Limit 4: Theorem 3 (balanced optimal nucleation) AND Corollary 3b (central asymmetric nucleation)
    # exact analytical step-response verification on a uniform 1D synthetic ridge
    L_u = 30.0  # R_E
    di_u = 0.3  # R_E => L_supp = 3.0 R_E => eps_supp = 0.10
    v_tot_u = 0.015  # R_E/s (~ 95.6 km/s)
    eta_e_u = 0.80
    E_u = 0.005  # V/m
    n_sg = 600
    ds_u = L_u / n_sg
    eps_supp_u = (10.0 * di_u) / L_u  # 0.10
    eps_seed_u = (2.0 * di_u) / L_u   # 0.02
    xi_opt_u = 1.0 - eta_e_u + (eta_e_u - 0.5) * eps_seed_u  # 0.206 (both tips reach walls together!)

    def make_synth_snap(xi_seed):
        # Place a negligible 1e-7 peak at cell index corresponding to xi_seed so nucleation occurs cleanly at xi_seed
        E_arr = np.full(n_sg, E_u)
        k_pk = int(np.clip(np.round(xi_seed * n_sg - 0.5), 0, n_sg - 1))
        E_arr[k_pk] = E_u * (1.0 + 1e-7)
        xi_actual = (k_pk + 0.5) / float(n_sg)
        return {
            "clk": 180.0, "L_tot": L_u, "ds_RE": ds_u,
            "E_g": E_arr, "di_RE": np.full(n_sg, di_u),
            "ve_RE_s": np.full(n_sg, eta_e_u * v_tot_u),
            "vi_RE_s": np.full(n_sg, (1.0 - eta_e_u) * v_tot_u),
            "xyz": np.stack([np.zeros(n_sg), np.linspace(15.0, -15.0, n_sg), np.zeros(n_sg)], axis=-1),
            "phi_stat_kV": E_u * (L_u - 10.0 * di_u) * R_E_M * 1e-3,
            "phi_M2_kV": E_u * L_u * R_E_M * 1e-3,
            "L_stat_act_RE": L_u - 10.0 * di_u,
        }, xi_actual

    synth_opt, xi_opt_act = make_synth_snap(xi_opt_u)
    synth_ctr, xi_ctr_act = make_synth_snap(0.50)

    thm3_checks = []
    cor3b_checks = []
    for Da_T in [0.05, 0.08, 0.20, 0.50, 0.98, 1.50, 3.00, 10.0]:
        T_dur = Da_T * L_u / v_tot_u
        t_u = np.linspace(0.0, T_dur, 601)
        c_u = np.full_like(t_u, 180.0)

        dyn_opt = run_dynamic_spreading_from_table(
            np.array([180.0]), [synth_opt], t_u, c_u,
            ell_supp=10.0, tau_onset_s=0.0, L_seed_di=2.0, init_fully_active=False
        )
        ana_opt = float(theorem3_step_flux_ratio(Da_T, eps_supp_u, eps_seed_u))
        thm3_checks.append({
            "Da_T": Da_T,
            "num_ratio": round(dyn_opt["flux_ratio_dyn_stat"], 5),
            "theorem3_exact": round(ana_opt, 5),
            "abs_err": float(abs(dyn_opt["flux_ratio_dyn_stat"] - ana_opt)),
        })

        dyn_ctr = run_dynamic_spreading_from_table(
            np.array([180.0]), [synth_ctr], t_u, c_u,
            ell_supp=10.0, tau_onset_s=0.0, L_seed_di=2.0, init_fully_active=False
        )
        ana_ctr = float(theorem3b_asymmetric_step_flux_ratio(Da_T, eps_supp_u, eps_seed_u, xi0=xi_ctr_act, eta_e=eta_e_u))
        cor3b_checks.append({
            "Da_T": Da_T,
            "num_ratio_center": round(dyn_ctr["flux_ratio_dyn_stat"], 5),
            "corollary3b_exact": round(ana_ctr, 5),
            "abs_err": float(abs(dyn_ctr["flux_ratio_dyn_stat"] - ana_ctr)),
            "penalty_vs_thm3": round(ana_ctr - ana_opt, 5),
        })

    # Theorem 0 Demo: Unconstrained DP zig-zag divergence vs. well-posed streamline foliation at clk=90 deg
    ys_d = np.linspace(-12.5, 12.5, 61)
    zs_d = np.linspace(-12.5, 12.5, 61)
    YY_d, ZZ_d = np.meshgrid(ys_d, zs_d, indexing="ij")
    val_d = (YY_d ** 2 + ZZ_d ** 2) <= 12.5 ** 2
    st_d = mp.upstream_states_on_mp(YY_d, ZZ_d, 0.0, B_90)
    thm0_demo = []
    for mslope in [0.5, 1.0, 2.0, 4.0, 8.0]:
        phi_zz = unconstrained_dp_zigzag_demo(
            ys_d, zs_d, val_d, mp.R_MP, st_d["e1"], st_d["e2"],
            st_d["B1_1"], st_d["B1_2"], st_d["B2_1"], st_d["B2_2"],
            st_d["n1"], st_d["n2"], st_d["beta1"], st_d["beta2"],
            st_d["v1_1"], st_d["v1_2"], st_d["theta_s"], max_slope=mslope
        )
        thm0_demo.append({"max_slope": mslope, "unconstrained_dp_Phi_kV": round(phi_zz, 2)})

    part2 = {
        "limit1_southward_equator_z_rms_RE": z_rms_south,
        "limit1_dist_to_mhd_sep_RE": d_sep_south,
        "limit2_zero_cutoff_M3_vs_M2_rel_diff": lim2_rel_diff,
        "limit3_huang_liu_eq1_checks": hl_checks,
        "limit4_theorem3_balanced_opt_checks": thm3_checks,
        "limit4b_corollary3b_center_asym_checks": cor3b_checks,
        "theorem0_unconstrained_zigzag_demo_clk90": thm0_demo,
        "theorem0_wellposed_streamline_clk90_kV": round(res_lim2["eval_M2"]["phi_static_kV"], 2),
        "elapsed_s": round(time.time() - t2, 2),
    }
    print(f"  Limit 1 z_rms={z_rms_south:.4f} R_E, d_sep={d_sep_south:.4f} R_E | Limit 2 rel_diff={lim2_rel_diff:.2e}")
    print(f"  Limit 3 max Huang-Liu err={max(c['abs_err'] for c in hl_checks):.2e} | Thm3 max err={max(c['abs_err'] for c in thm3_checks):.2e} | Cor3b max err={max(c['abs_err'] for c in cor3b_checks):.2e}")
    print(f"  Theorem 0 zigzag demo (clk=90): " + ", ".join(f"S={r['max_slope']}:{r['unconstrained_dp_Phi_kV']}kV" for r in thm0_demo) + f" vs streamline={part2['theorem0_wellposed_streamline_clk90_kV']}kV")
    save_json("part2_limits_and_theorems.json", part2)

    # =========================================================================
    # PART 3: Full 4-Model Comparison Across IMF Clock Angle & Dipole Tilt
    #         (Baseline resolution: ny=nz=101, n_ang=180, n_seed=101, ds_str=0.12)
    # =========================================================================
    print("\n--- PART 3: Full 4-Model Static Comparison (Baseline 101x101) ---")
    t3 = time.time()
    static_rows = []
    saved_curves = {}
    clks_psi0 = [0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0, 165.0, 180.0]
    clks_psi15 = [0.0, 15.0, 45.0, 90.0, 135.0, 180.0]
    clks_psi30 = [0.0, 45.0, 90.0, 135.0, 180.0]

    for psi_deg, clks in [(0.0, clks_psi0), (15.0, clks_psi15), (30.0, clks_psi30)]:
        psi = np.deg2rad(psi_deg)
        for clk in clks:
            th = np.deg2rad(clk)
            B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
            res = solve_all_static_models(
                mp, psi, B_imf, ny=101, nz=101, n_ang=180, n_seed=101, ds_str=0.12
            )
            e1, e2, e3 = res["eval_M1"], res["eval_M2"], res["eval_M3"]
            e3N, e3S = res["eval_M3_N"], res["eval_M3_S"]
            sep_pts = sep_cache[(psi_deg, clk)]["points"] if (psi_deg, clk) in sep_cache else np.empty((0, 3))
            d_sep_m1 = curve_sym_rms_distance(sep_pts, res["pts_M1_shear"], psi) if len(sep_pts) > 1 else None
            d_sep_m2 = curve_sym_rms_distance(sep_pts, res["pts_M2_static"], psi) if len(sep_pts) > 1 else None
            d_sep_m3 = curve_sym_rms_distance(sep_pts, res["pts_M3_coupled"], psi) if len(sep_pts) > 1 else None
            d_m2_m3 = curve_subsolar_rms_distance(res["pts_M2_static"], res["pts_M3_coupled"])
            d_sym_m2_m3 = curve_sym_rms_distance(res["pts_M2_static"], res["pts_M3_coupled"], psi)
            z_m2 = float(np.mean(res["pts_M2_static"][:, 2]))
            z_m3 = float(np.mean(res["pts_M3_coupled"][:, 2]))
            row = {
                "psi_deg": psi_deg, "clock_deg": clk,
                "Phi_M1_static_kV": round(e1["phi_static_kV"], 2),
                "Phi_M1_coupled_kV": round(e1["phi_coupled_kV"], 2),
                "Phi_M2_static_kV": round(e2["phi_static_kV"], 2),
                "Phi_M2_eval_coupled_kV": round(e2["phi_coupled_kV"], 2),
                "Phi_M3_coupled_kV": round(e3["phi_coupled_kV"], 2),
                "Phi_M3_gated_noHL_kV": round(e3["phi_gated_kV"], 2),
                "Phi_M3_dualNS_kV": round(res["phi_M3_dualNS_kV"], 2),
                "min_sep_NS_RE": round(res["min_sep_NS_RE"], 2),
                "frac_reduction_M3_vs_M2": round((e3["phi_coupled_kV"] - e2["phi_static_kV"]) / max(e2["phi_static_kV"], 1e-12), 4),
                "L_M2_RE": round(e2["L_total_RE"], 2),
                "L_M3_total_RE": round(e3["L_total_RE"], 2),
                "L_M3_active_RE": round(e3["L_active_RE"], 2),
                "active_frac_M3": round(e3["L_active_RE"] / max(e3["L_total_RE"], 1e-12), 4),
                "mean_z_M2_RE": round(z_m2, 2),
                "mean_z_M3_RE": round(z_m3, 2),
                "d_Sep_M1_RE": round(d_sep_m1, 3) if d_sep_m1 is not None else None,
                "d_Sep_M2_RE": round(d_sep_m2, 3) if d_sep_m2 is not None else None,
                "d_Sep_M3_RE": round(d_sep_m3, 3) if d_sep_m3 is not None else None,
                "d_M2_M3_RE": round(d_m2_m3, 3),
                "d_sym_M2_M3_RE": round(d_sym_m2_m3, 3),
                "mean_v_spread_kms": round(e3["mean_v_spread_kms"], 2),
            }
            static_rows.append(row)
            if psi_deg == 0.0 and clk in (180.0, 135.0, 90.0, 45.0, 15.0):
                saved_curves[(psi_deg, clk)] = {
                    "sep": sep_pts, "M1": res["pts_M1_shear"], "M2": res["pts_M2_static"], "M3": res["pts_M3_coupled"],
                    "E_opt": res["E_opt"], "ys": res["ys"], "zs": res["zs"],
                }
            if psi_deg in (0.0, 15.0) and clk in (0.0, 15.0, 45.0, 90.0, 135.0, 180.0):
                print(
                    f"  psi={psi_deg:4.1f} clk={clk:5.1f} | M2={e2['phi_static_kV']:5.1f} -> M3={e3['phi_coupled_kV']:5.1f} kV "
                    f"({100*row['frac_reduction_M3_vs_M2']:+5.1f}%) | L_act={e3['L_active_RE']:4.1f}/{e3['L_total_RE']:4.1f} "
                    f"| d(Sep,M1/M2/M3)={str(row['d_Sep_M1_RE'])}/{str(row['d_Sep_M2_RE'])}/{str(row['d_Sep_M3_RE'])} | d_sym(M2,M3)={d_sym_m2_m3:.2f}"
                )

    # Sensitivity check at psi=0, clk=90 and clk=45: hard vs smooth Swisdak gate; Birn (2010) compressible factor
    sens_rows = []
    for clk in [180.0, 90.0, 45.0, 15.0]:
        th = np.deg2rad(clk)
        B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
        r_base = solve_all_static_models(mp, 0.0, B_imf, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15)
        r_smoo = solve_all_static_models(mp, 0.0, B_imf, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15, smooth_dia=True)
        r_comp = solve_all_static_models(mp, 0.0, B_imf, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15, compressible=True)
        r_k05 = solve_all_static_models(mp, 0.0, B_imf, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15, kappa_dia=0.5)
        sens_rows.append({
            "clock_deg": clk,
            "hard_incomp_k1_M3_kV": round(r_base["eval_M3"]["phi_coupled_kV"], 2),
            "smooth_dia_M3_kV": round(r_smoo["eval_M3"]["phi_coupled_kV"], 2),
            "compressible_Birn10_M3_kV": round(r_comp["eval_M3"]["phi_coupled_kV"], 2),
            "kappa_dia_0p5_M3_kV": round(r_k05["eval_M3"]["phi_coupled_kV"], 2),
            "d_hard_vs_smooth_RE": round(curve_subsolar_rms_distance(r_base["pts_M3_coupled"], r_smoo["pts_M3_coupled"]), 3),
        })

    part3 = {"static_sweep": static_rows, "sensitivity": sens_rows, "elapsed_s": round(time.time() - t3, 2)}
    save_json("part3_static_models.json", part3)

    # =========================================================================
    # PART 4: Theorem 1 (Finite-Length Shutdown) & Theorem 2 (First-Order Path Jump)
    # =========================================================================
    print("\n--- PART 4: Theorem 1 (Shutdown) & Theorem 2 (First-Order Path Jump) ---")
    t4 = time.time()

    # 4a. Exact Theorem 1 finite-length shutdown thresholds & planetary scale sweep
    #     using ONE clearly defined, streamline-independent ion inertial length:
    #       d_{i,sw}(lambda) = lambda * sqrt(m_p / (mu_0 * n_sw * e^2)) (upstream solar wind),
    #     alongside the exact Theorem 1 critical-segment effective ratio R_MP / d_i_eff = 10 * R_MP / L_elig_max.
    thm1_thresholds_101 = []
    thm1_thresholds_81 = []
    scale_rows = []
    base_scales = [1.0, 2.5, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 55.0, 60.0, 70.0, 80.0, 100.0, 140.0, 300.0]
    for clk in [180.0, 90.0, 45.0, 30.0, 15.0, 0.0]:
        th = np.deg2rad(clk)
        B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
        t101 = compute_theorem1_shutdown_threshold(
            mp, 0.0, B_imf, ny=101, nz=101, n_ang=180, n_seed=101, ds_str=0.12,
            verify_bisection=True, di_scales_sweep=base_scales
        )
        t81 = compute_theorem1_shutdown_threshold(
            mp, 0.0, B_imf, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15,
            verify_bisection=True, di_scales_sweep=None
        )
        row101 = {"clock_deg": clk, **{k: v for k, v in t101.items() if k != "sweep"}}
        row81 = {"clock_deg": clk, **{k: v for k, v in t81.items() if k != "sweep"}}
        thm1_thresholds_101.append(row101)
        thm1_thresholds_81.append(row81)
        for sw in t101["sweep"]:
            scale_rows.append({"clock_deg": clk, **sw})
        # Also include exact critical zero point in scale_rows for clean curve termination
        scale_rows.append({
            "clock_deg": clk,
            "di_scale": row101["di_scale_crit_bisect"],
            "R_MP_over_di_sw": row101["R_MP_over_di_sw_crit"],
            "R_MP_over_di_eff": row101["R_MP_over_di_eff_crit"],
            "Phi_M2_kV": t101["sweep"][0]["Phi_M2_kV"],
            "Phi_M3_kV": 0.0,
            "Phi_M3_over_M3_di1": 0.0,
            "L_active_RE": 0.0,
            "mean_z_M3_RE": row101["mean_z_crit_RE"],
        })
        print(
            f"  Thm1 clk={clk:5.1f}: lam_crit={row101['di_scale_crit_thm1']:6.2f} (bisect={row101['di_scale_crit_bisect']:6.2f}) | "
            f"R/di_sw_crit={row101['R_MP_over_di_sw_crit']:5.2f} (81^2: {row81['R_MP_over_di_sw_crit']:5.2f}) | "
            f"R/di_eff_crit={row101['R_MP_over_di_eff_crit']:5.2f} | L_elig_max={row101['L_elig_max_RE']:.2f} R_E | "
            f"Phi(0.995/1.005)={row101['Phi_at_0p995_crit_kV']:.3f}/{row101['Phi_at_1p005_crit_kV']:.3f} kV"
        )

    # 4b. Earth High-Beta Magnetosheath First-Order Path-Jump Sweep (baseline 101x101!)
    beta_jump_rows = []
    for clk in [45.0, 50.0, 60.0]:
        th = np.deg2rad(clk)
        B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
        for bsc in [1.0, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.0]:
            res = solve_all_static_models(mp, 0.0, B_imf, ny=101, nz=101, n_ang=180, n_seed=101, ds_str=0.12, beta_sh_scale=bsc)
            e2, e3 = res["eval_M2"], res["eval_M3"]
            d23 = curve_subsolar_rms_distance(res["pts_M2_static"], res["pts_M3_coupled"])
            d23_sym = curve_sym_rms_distance(res["pts_M2_static"], res["pts_M3_coupled"], 0.0)
            z2 = float(np.mean(res["pts_M2_static"][:, 2]))
            z3 = float(np.mean(res["pts_M3_coupled"][:, 2]))
            beta_jump_rows.append({
                "clock_deg": clk, "beta_sh_scale": bsc,
                "Phi_M2_kV": round(e2["phi_static_kV"], 2),
                "Phi_M3_kV": round(e3["phi_coupled_kV"], 2),
                "L_act_M3_RE": round(e3["L_active_RE"], 2),
                "mean_z_M2_RE": round(z2, 2),
                "mean_z_M3_RE": round(z3, 2),
                "d_M2_M3_RE": round(d23, 3),
                "d_sym_M2_M3_RE": round(d23_sym, 3),
            })

    # 4c. Direct numerical verification of Theorem 2 exact formula L_supp_jump = (E_h*L_h - E_l*L_l)/(E_h - E_l):
    # At clk = 45 deg, beta_sh_scale = 1.20, the shorter higher-rate subsolar ridge (<z>=+2.16 R_E) strictly
    # beats the longer lower-rate cusp ridge (<z>=+8.82 R_E) at L_supp=0, then jumps to the cusp ridge at
    # Theorem 2's predicted L_supp_jump!
    th45 = np.deg2rad(45.0)
    B45 = np.array([0.0, 5.0 * np.sin(th45), 5.0 * np.cos(th45)])
    pts_branch_sub = solve_all_static_models(mp, 0.0, B45, ny=101, nz=101, n_ang=180, n_seed=101, ds_str=0.12, beta_sh_scale=1.20, ell_supp=0.0)["pts_M2_static"]
    pts_branch_cusp = solve_all_static_models(mp, 0.0, B45, ny=101, nz=101, n_ang=180, n_seed=101, ds_str=0.12, beta_sh_scale=2.5, ell_supp=0.0)["pts_M3_coupled"]
    ev_sub_0 = evaluate_curve_exact(mp, pts_branch_sub, 0.0, B45, beta_sh_scale=1.20, ell_supp=0.0)
    ev_cusp_0 = evaluate_curve_exact(mp, pts_branch_cusp, 0.0, B45, beta_sh_scale=1.20, ell_supp=0.0)
    Eh = ev_sub_0["phi_gated_kV"] / max(ev_sub_0["L_gated_RE"], 1e-9)
    Lh = ev_sub_0["L_gated_RE"]
    El = ev_cusp_0["phi_gated_kV"] / max(ev_cusp_0["L_gated_RE"], 1e-9)
    Ll = ev_cusp_0["L_gated_RE"]
    L_jump_pred = theorem2_jump_threshold(Eh, Lh, El, Ll)

    # Scan di_scale continuously to locate exact numerical crossing where Phi(cusp) overtakes Phi(subsolar)
    ds_scan = np.linspace(0.5, 45.0, 90)
    diff_sc = []
    L_jump_num = None
    prev_entry = None
    for dscl in ds_scan:
        es_i = evaluate_curve_exact(mp, pts_branch_sub, 0.0, B45, beta_sh_scale=1.20, ell_supp=10.0, di_scale=float(dscl))
        ec_i = evaluate_curve_exact(mp, pts_branch_cusp, 0.0, B45, beta_sh_scale=1.20, ell_supp=10.0, di_scale=float(dscl))
        Ls_i = float(10.0 * np.median(es_i["di_arr_RE"]))
        entry = (Ls_i, es_i["phi_coupled_kV"], ec_i["phi_coupled_kV"])
        diff_sc.append(entry)
        if prev_entry is not None and L_jump_num is None:
            d0 = prev_entry[1] - prev_entry[2]
            d1 = entry[1] - entry[2]
            if d0 > 0.0 and d1 <= 0.0:
                frac = d0 / max(d0 - d1, 1e-12)
                L_jump_num = prev_entry[0] + frac * (entry[0] - prev_entry[0])
        prev_entry = entry

    # Compute exact inhomogeneous ion-drifting-end slope (Theorem 2b) from small-L_supp derivative!
    es_eps = evaluate_curve_exact(mp, pts_branch_sub, 0.0, B45, beta_sh_scale=1.20, ell_supp=10.0, di_scale=0.5)
    ec_eps = evaluate_curve_exact(mp, pts_branch_cusp, 0.0, B45, beta_sh_scale=1.20, ell_supp=10.0, di_scale=0.5)
    Ls_eps_s = float(10.0 * np.median(es_eps["di_arr_RE"]))
    Ls_eps_c = float(10.0 * np.median(ec_eps["di_arr_RE"]))
    slope_sub_end = (ev_sub_0["phi_gated_kV"] - es_eps["phi_coupled_kV"]) / max(Ls_eps_s, 1e-12)
    slope_cusp_end = (ev_cusp_0["phi_gated_kV"] - ec_eps["phi_coupled_kV"]) / max(Ls_eps_c, 1e-12)
    L_jump_inhom = (ev_sub_0["phi_gated_kV"] - ev_cusp_0["phi_gated_kV"]) / max(slope_sub_end - slope_cusp_end, 1e-12)

    part4 = {
        "theorem1_shutdown_thresholds_101": thm1_thresholds_101,
        "theorem1_shutdown_thresholds_81": thm1_thresholds_81,
        "scale_sweep": scale_rows,
        "beta_jump_sweep": beta_jump_rows,
        "thm2_two_branch_clk45_b1p2": {
            "subsolar_z_RE": round(float(np.mean(pts_branch_sub[:, 2])), 2),
            "cusp_z_RE": round(float(np.mean(pts_branch_cusp[:, 2])), 2),
            "subsolar_E_kV_RE": round(Eh, 3), "subsolar_L_gated_RE": round(Lh, 2), "subsolar_Phi0_kV": round(ev_sub_0["phi_gated_kV"], 2),
            "cusp_E_kV_RE": round(El, 3), "cusp_L_gated_RE": round(Ll, 2), "cusp_Phi0_kV": round(ev_cusp_0["phi_gated_kV"], 2),
            "subsolar_end_slope_kV_RE": round(float(slope_sub_end), 3),
            "cusp_end_slope_kV_RE": round(float(slope_cusp_end), 3),
            "theorem2_uniform_L_supp_jump_RE": round(float(L_jump_pred), 3),
            "theorem2b_inhom_end_L_supp_jump_RE": round(float(L_jump_inhom), 3),
            "numerical_3D_crossing_L_supp_RE": round(float(L_jump_num), 3) if L_jump_num is not None else None,
            "scan_sample": [{"L_supp_RE": round(a, 3), "Phi_sub_kV": round(b, 2), "Phi_cusp_kV": round(c, 2)} for a, b, c in diff_sc[::5]],
        },
        "elapsed_s": round(time.time() - t4, 2),
    }
    b45_rows = [r for r in beta_jump_rows if r["clock_deg"] == 45.0]
    print(f"  Beta jump at clk=45: b*1.35 z={b45_rows[2]['mean_z_M3_RE']} (d_sym={b45_rows[2]['d_sym_M2_M3_RE']}) -> b*1.50 z={b45_rows[3]['mean_z_M3_RE']} (d_sym={b45_rows[3]['d_sym_M2_M3_RE']} R_E)")
    print(f"  Theorem 2 crossing (clk=45, b=1.20): uniform={L_jump_pred:.3f}, inhom_end={L_jump_inhom:.3f} vs 3D numerical={L_jump_num:.3f} R_E")
    save_json("part4_theorems12.json", part4)

    # =========================================================================
    # PART 5: Dynamic 3D X-Line Spreading (Model 4a + Model 4b + Step Response)
    # =========================================================================
    print("\n--- PART 5: Dynamic X-Line Spreading, Flux Deficit & Hysteresis ---")
    t5 = time.time()
    # Precompute 73-node (2.5 deg) drift clock table ONCE (psi0_hemisphere="auto" -> strict global
    # max southern branch for B_y >= 0 with ZERO N<->S mirror-twin flips!) and slice to 37 nodes
    # (5 deg) for baseline; also precompute the mirror northern twin table for direct comparison!
    clk_nodes_73 = np.linspace(0.0, 180.0, 73)
    clk_tab_73, tbl_drift_73 = precompute_clock_table(
        mp, clk_nodes_73, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15,
        L_cs_over_di=3.0, eta_e=0.80, n_s_grid=480, psi0_hemisphere="auto"
    )
    clk_tab, tbl_drift = resample_clock_table(clk_tab_73[::2], tbl_drift_73[::2], n_s_grid=240)
    clk_nodes = clk_tab
    _, tbl_drift_north = precompute_clock_table(
        mp, clk_nodes, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15,
        L_cs_over_di=3.0, eta_e=0.80, n_s_grid=240, psi0_hemisphere="north"
    )
    _, tbl_alfv = precompute_clock_table(
        mp, clk_nodes, ny=81, nz=81, n_ang=120, n_seed=81, ds_str=0.15,
        L_cs_over_di=0.5, eta_e=0.80, n_s_grid=240, psi0_hemisphere="auto"
    )

    # 5a. Cyclic IMF rotation 180 -> 0 -> 180 deg across tau_rot and spreading regimes
    cyclic_rows = []
    saved_hyst_series = {}
    for regime, tbl, Lcs_val in [("drift_Lcs3di", tbl_drift, 3.0), ("alfven_Lcs0p5di", tbl_alfv, 0.5)]:
        for tau_min in [5.0, 15.0, 30.0, 60.0, 180.0]:
            T_tot = 2.0 * tau_min * 60.0
            dt = min(5.0, T_tot / 360.0)
            t_arr = np.arange(0.0, T_tot + 0.5 * dt, dt)
            clk_arr = 90.0 * (1.0 + np.cos(2.0 * np.pi * t_arr / T_tot))
            dyn = run_dynamic_spreading_from_table(clk_tab, tbl, t_arr, clk_arr, tau_onset_s=60.0, init_fully_active=True)
            half = len(t_arr) // 2
            i_sn = int(np.argmin(np.abs(clk_arr[:half] - 90.0)))
            i_ns = half + int(np.argmin(np.abs(clk_arr[half:] - 90.0)))
            hyst_area = float(-np.trapezoid(dyn["phi_dyn_kV"], clk_arr))
            # Characteristic Damkohler number Da_rot = <v_tot> * tau_rot / <L_act>
            v_char = float(np.mean([d["mean_v_kms"] for d in tbl if d["clk"] >= 60.0]))
            L_char_km = 20.0 * R_E_M * 1e-3  # ~20 R_E active dayside span
            Da_rot = v_char * (tau_min * 60.0) / L_char_km
            row = {
                "regime": regime, "L_cs_over_di": Lcs_val, "tau_rot_min": tau_min,
                "Da_rot": round(Da_rot, 3),
                "psi_dyn_MWb": round(dyn["psi_dyn_MWb"], 2),
                "psi_stat_MWb": round(dyn["psi_stat_MWb"], 2),
                "psi_M2_MWb": round(dyn["psi_M2_MWb"], 2),
                "ratio_dyn_stat": round(dyn["flux_ratio_dyn_stat"], 4),
                "ratio_dyn_M2": round(dyn["flux_ratio_dyn_M2"], 4),
                "Phi90_SN_kV": round(float(dyn["phi_dyn_kV"][i_sn]), 2),
                "Phi90_NS_kV": round(float(dyn["phi_dyn_kV"][i_ns]), 2),
                "hyst_area_kV_deg": round(hyst_area, 1),
            }
            cyclic_rows.append(row)
            if tau_min in (15.0, 30.0):
                saved_hyst_series[(regime, tau_min)] = dyn
            print(f"  [{regime:15s}] tau={tau_min:5.1f}m (Da={Da_rot:5.2f}) | dyn/stat={row['ratio_dyn_stat']:.4f} dyn/M2={row['ratio_dyn_M2']:.4f} | Phi90 S->N={row['Phi90_SN_kV']:5.1f} vs N->S={row['Phi90_NS_kV']:5.1f} | Hyst={hyst_area:+8.1f}")

    # 5a-ii. Repeated Periodic Limit Cycle (3 consecutive cycles, measuring closed Cycle 3!)
    periodic_rows = []
    saved_periodic_15 = None
    for regime, tbl, Lcs_val, taus in [
        ("drift_Lcs3di", tbl_drift, 3.0, [5.0, 15.0, 30.0, 60.0]),
        ("alfven_Lcs0p5di", tbl_alfv, 0.5, [5.0, 15.0, 30.0]),
    ]:
        for tau_min in taus:
            T_cyc = 2.0 * tau_min * 60.0
            n_per_cyc = max(360, int(round(T_cyc / 5.0)))
            dt = T_cyc / n_per_cyc
            t_3 = np.arange(0, 3 * n_per_cyc + 1) * dt
            clk_3 = 90.0 * (1.0 + np.cos(2.0 * np.pi * t_3 / T_cyc))
            dyn_3 = run_dynamic_spreading_from_table(clk_tab, tbl, t_3, clk_3, tau_onset_s=60.0, init_fully_active=True)
            sl = slice(2 * n_per_cyc, 3 * n_per_cyc + 1)
            t_c3 = t_3[sl]
            c_c3 = clk_3[sl]
            p_dyn3 = dyn_3["phi_dyn_kV"][sl]
            p_stat3 = dyn_3["phi_stat_kV"][sl]
            p_m23 = dyn_3["phi_M2_kV"][sl]
            psi_d3 = float(np.trapezoid(p_dyn3, t_c3) * 1e-3)
            psi_s3 = float(np.trapezoid(p_stat3, t_c3) * 1e-3)
            psi_m3 = float(np.trapezoid(p_m23, t_c3) * 1e-3)
            h_c3 = float(-np.trapezoid(p_dyn3, c_c3))
            half3 = len(t_c3) // 2
            i_sn3 = int(np.argmin(np.abs(c_c3[:half3] - 90.0)))
            i_ns3 = half3 + int(np.argmin(np.abs(c_c3[half3:] - 90.0)))
            periodic_rows.append({
                "regime": regime, "L_cs_over_di": Lcs_val, "tau_rot_min": tau_min,
                "Phi_start_kV": round(float(p_dyn3[0]), 2),
                "Phi_end_kV": round(float(p_dyn3[-1]), 2),
                "psi_dyn_MWb": round(psi_d3, 2),
                "ratio_dyn_stat": round(psi_d3 / max(psi_s3, 1e-12), 4),
                "ratio_dyn_M2": round(psi_d3 / max(psi_m3, 1e-12), 4),
                "Phi90_SN_kV": round(float(p_dyn3[i_sn3]), 2),
                "Phi90_NS_kV": round(float(p_dyn3[i_ns3]), 2),
                "hyst_area_kV_deg": round(h_c3, 1),
            })
            if regime == "drift_Lcs3di" and tau_min == 15.0:
                saved_periodic_15 = {"clock_deg": c_c3, "phi_dyn_kV": p_dyn3}
            print(f"  [Periodic C3 {regime:14s}] tau={tau_min:4.1f}m | start={p_dyn3[0]:5.1f} end={p_dyn3[-1]:5.1f} kV | dyn/stat={psi_d3/psi_s3:.4f} | Hyst={h_c3:+8.1f}")

    # 5a-iii. Detachment-distance sensitivity, spreading-off initial-line decomposition,
    #         inactive-start baseline, and northern-twin mirror-branch comparison
    sens_dyn_rows = []
    for branch_name, tbl_b in [("strict_max_south", tbl_drift), ("mirror_twin_north", tbl_drift_north)]:
        for tau_min in [5.0, 15.0, 30.0, 60.0, 180.0]:
            T_tot = 2.0 * tau_min * 60.0
            dt = min(5.0, T_tot / 360.0)
            t_arr = np.arange(0.0, T_tot + 0.5 * dt, dt)
            clk_arr = 90.0 * (1.0 + np.cos(2.0 * np.pi * t_arr / T_tot))
            d_map = {}
            for dc_lbl, dc_val in [("d_1p0", 1.0), ("d_2p0", 2.0), ("d_2p5", 2.5), ("d_5p0", 5.0), ("d_off", 1e6)]:
                dr = run_dynamic_spreading_from_table(
                    clk_tab, tbl_b, t_arr, clk_arr, tau_onset_s=60.0,
                    init_fully_active=True, transverse_coherence_RE=dc_val
                )
                d_map[dc_lbl] = round(dr["flux_ratio_dyn_stat"], 4)
            dr_v0 = run_dynamic_spreading_from_table(
                clk_tab, tbl_b, t_arr, clk_arr, tau_onset_s=60.0,
                init_fully_active=True, transverse_coherence_RE=2.5, speed_scale=0.0
            )
            dr_inact = run_dynamic_spreading_from_table(
                clk_tab, tbl_b, t_arr, clk_arr, tau_onset_s=60.0,
                init_fully_active=False, transverse_coherence_RE=2.5, speed_scale=1.0
            )
            r_base = d_map["d_2p5"]
            r_v0 = round(dr_v0["flux_ratio_dyn_stat"], 4)
            row_s = {
                "branch": branch_name,
                "tau_rot_min": tau_min,
                **d_map,
                "ratio_spreading_off_v0": r_v0,
                "spreading_added_delta": round(r_base - r_v0, 4),
                "ratio_init_inactive": round(dr_inact["flux_ratio_dyn_stat"], 4),
            }
            # Periodic Cycle 3 check for tau <= 60 min (including spreading-off and inactive-start invariance)
            if tau_min <= 60.0:
                T_cyc = 2.0 * tau_min * 60.0
                npc = max(360, int(round(T_cyc / 5.0)))
                dt_c = T_cyc / npc
                t3 = np.arange(0, 3 * npc + 1) * dt_c
                c3 = 90.0 * (1.0 + np.cos(2.0 * np.pi * t3 / T_cyc))
                sl3 = slice(2 * npc, 3 * npc + 1)
                d3_T = run_dynamic_spreading_from_table(clk_tab, tbl_b, t3, c3, tau_onset_s=60.0, init_fully_active=True)
                d3_F = run_dynamic_spreading_from_table(clk_tab, tbl_b, t3, c3, tau_onset_s=60.0, init_fully_active=False)
                d3_0 = run_dynamic_spreading_from_table(clk_tab, tbl_b, t3, c3, tau_onset_s=60.0, init_fully_active=True, speed_scale=0.0)
                ps3 = float(np.trapezoid(d3_T["phi_stat_kV"][sl3], t3[sl3]) * 1e-3)
                row_s["periodic_C3_initT"] = round(float(np.trapezoid(d3_T["phi_dyn_kV"][sl3], t3[sl3]) * 1e-3) / ps3, 4)
                row_s["periodic_C3_initF"] = round(float(np.trapezoid(d3_F["phi_dyn_kV"][sl3], t3[sl3]) * 1e-3) / ps3, 4)
                row_s["periodic_C3_v0"] = round(float(np.trapezoid(d3_0["phi_dyn_kV"][sl3], t3[sl3]) * 1e-3) / ps3, 4)
            sens_dyn_rows.append(row_s)
            if branch_name == "strict_max_south" or tau_min in (5.0, 15.0):
                print(
                    f"  [Sens {branch_name:17s}] tau={tau_min:5.1f}m | d=1/2/2.5/5/off: "
                    f"{d_map['d_1p0']:.3f}/{d_map['d_2p0']:.3f}/{d_map['d_2p5']:.3f}/{d_map['d_5p0']:.3f}/{d_map['d_off']:.3f} | "
                    f"v=0:{r_v0:.3f} (+spread:{r_base - r_v0:+.3f}) | init=F:{row_s['ratio_init_inactive']:.3f}"
                )

    # Quasi-static limit verification: v_spread * 200, tau_onset = 0
    T_lim = 2.0 * 30.0 * 60.0
    t_lim = np.arange(0.0, T_lim + 2.5, 5.0)
    clk_lim = 90.0 * (1.0 + np.cos(2.0 * np.pi * t_lim / T_lim))
    dyn_qslim = run_dynamic_spreading_from_table(clk_tab, tbl_drift, t_lim, clk_lim, tau_onset_s=0.0, speed_scale=200.0)
    qslim_hyst = float(-np.trapezoid(dyn_qslim["phi_dyn_kV"], clk_lim))

    # 5b. Sudden Southward Turning Step Response (15 -> 180 deg and 15 -> 90 deg) vs Theorem 3
    step_rows = []
    for target_clk in [180.0, 90.0]:
        idx_t = int(np.argmin(np.abs(clk_tab - target_clk)))
        d_tgt = tbl_drift[idx_t]
        v_avg_RE_s = float(np.mean(d_tgt["ve_RE_s"] + d_tgt["vi_RE_s"]))
        L_act_tot = float(d_tgt["L_stat_act_RE"] + 10.0 * np.median(d_tgt["di_RE"]))
        eps_s = float(10.0 * np.median(d_tgt["di_RE"]) / max(L_act_tot, 1e-6))
        eps_0 = float(2.0 * np.median(d_tgt["di_RE"]) / max(L_act_tot, 1e-6))
        for T_min in [2.0, 5.0, 10.0, 20.0, 40.0, 80.0]:
            T_s = T_min * 60.0
            dt_s = min(5.0, T_s / 200.0)
            t_s = np.arange(0.0, T_s + 0.5 * dt_s, dt_s)
            c_s = np.full_like(t_s, target_clk)
            dyn_s = run_dynamic_spreading_from_table(
                np.array([target_clk]), [d_tgt], t_s, c_s,
                ell_supp=10.0, tau_onset_s=0.0, L_seed_di=2.0, init_fully_active=False
            )
            Da_T = v_avg_RE_s * T_s / max(L_act_tot, 1e-6)
            thm3_val = float(theorem3_step_flux_ratio(Da_T, eps_s, eps_0))
            cor3b_val = float(theorem3b_asymmetric_step_flux_ratio(Da_T, eps_s, eps_0, xi0=0.50, eta_e=0.80))
            step_rows.append({
                "target_clock_deg": target_clk, "T_min": T_min,
                "Da_T": round(Da_T, 3), "eps_supp": round(eps_s, 4),
                "num_3D_ratio": round(dyn_s["flux_ratio_dyn_stat"], 4),
                "theorem3_opt_bound": round(thm3_val, 4),
                "corollary3b_center_1D": round(cor3b_val, 4),
                "psi_dyn_MWb": round(dyn_s["psi_dyn_MWb"], 2),
                "psi_stat_MWb": round(dyn_s["psi_stat_MWb"], 2),
            })

    # 5c. Independent 2D Magnetopause-Manifold Upwind Spreading PDE Cross-Check (Model 4b)
    pde_tbl = precompute_2d_pde_table(mp, ny=51, nz=51, L_cs_over_di=3.0, psi0_hemisphere="auto")
    pde_crosscheck = []
    for tau_min in [5.0, 15.0, 30.0]:
        T_tot = 2.0 * tau_min * 60.0
        dt_p = min(10.0, T_tot / 180.0)
        t_p = np.arange(0.0, T_tot + 0.5 * dt_p, dt_p)
        c_p = 90.0 * (1.0 + np.cos(2.0 * np.pi * t_p / T_tot))
        d1 = run_dynamic_spreading_from_table(clk_tab, tbl_drift, t_p, c_p, tau_onset_s=60.0, init_fully_active=True)
        d2 = run_dynamic_spreading_2d_pde_from_table(pde_tbl, t_p, c_p, tau_onset_s=60.0, init_fully_active=True)
        half = len(t_p) // 2
        i_sn = int(np.argmin(np.abs(c_p[:half] - 90.0)))
        i_ns = half + int(np.argmin(np.abs(c_p[half:] - 90.0)))
        hyst_2d = float(-np.trapezoid(d2["phi_2d_kV"], c_p))
        pde_crosscheck.append({
            "tau_rot_min": tau_min,
            "ODE_4a_psi_MWb": round(d1["psi_dyn_MWb"], 2),
            "PDE_4b_psi_MWb": round(d2["psi_2d_MWb"], 2),
            "ODE_4a_ratio_stat": round(d1["flux_ratio_dyn_stat"], 4),
            "PDE_4b_ratio_stat": round(d2["psi_2d_MWb"] / max(d1["psi_stat_MWb"], 1e-12), 4),
            "ODE_4a_Phi90_SN_NS": [round(float(d1["phi_dyn_kV"][i_sn]), 1), round(float(d1["phi_dyn_kV"][i_ns]), 1)],
            "PDE_4b_Phi90_SN_NS": [round(float(d2["phi_2d_kV"][i_sn]), 1), round(float(d2["phi_2d_kV"][i_ns]), 1)],
            "PDE_4b_hyst_kV_deg": round(hyst_2d, 1),
        })
        print(f"  2D PDE check tau={tau_min:.0f}m: ODE_4a ratio={pde_crosscheck[-1]['ODE_4a_ratio_stat']:.3f} vs PDE_4b ratio={pde_crosscheck[-1]['PDE_4b_ratio_stat']:.3f} | PDE Phi90 S->N={pde_crosscheck[-1]['PDE_4b_Phi90_SN_NS'][0]} vs N->S={pde_crosscheck[-1]['PDE_4b_Phi90_SN_NS'][1]} kV")

    part5 = {
        "cyclic_rotation_sweep": cyclic_rows,
        "periodic_limit_cycle_sweep": periodic_rows,
        "detachment_and_initial_state_sensitivity": sens_dyn_rows,
        "quasistatic_limit_check": {
            "ratio_dyn_stat": round(dyn_qslim["flux_ratio_dyn_stat"], 5),
            "hyst_area_kV_deg": round(qslim_hyst, 2),
        },
        "step_turning_vs_theorem3": step_rows,
        "pde_2d_crosscheck": pde_crosscheck,
        "elapsed_s": round(time.time() - t5, 2),
    }
    save_json("part5_dynamic_spreading.json", part5)

    # =========================================================================
    # PART 6: Full 4-Level Convergence Tables (3 levels + 1 BEYOND baseline!)
    # =========================================================================
    print("\n--- PART 6: 4-Level Convergence Tables (incl. +1 level BEYOND baseline) ---")
    t6 = time.time()

    # C1: Static grid & streamline convergence at clk=90 deg (subsolar) and clk=15 deg (cusp)
    conv_static = []
    levels_static = [
        ("L1_coarse",   41,  45,  41, 0.35),
        ("L2_medium",   81,  90,  81, 0.18),
        ("L3_baseline", 101, 180, 101, 0.12),
        ("L4_beyond",   141, 360, 141, 0.06),
    ]
    for clk in [90.0, 15.0]:
        th = np.deg2rad(clk)
        B_imf = np.array([0.0, 5.0 * np.sin(th), 5.0 * np.cos(th)])
        prev_pts3 = None
        for tag, ng, na, ns, dss in levels_static:
            r = solve_all_static_models(mp, 0.0, B_imf, ny=ng, nz=ng, n_ang=na, n_seed=ns, ds_str=dss)
            e2, e3 = r["eval_M2"], r["eval_M3"]
            d_prev = curve_sym_rms_distance(prev_pts3, r["pts_M3_coupled"], 0.0) if prev_pts3 is not None else None
            prev_pts3 = r["pts_M3_coupled"]
            conv_static.append({
                "clock_deg": clk, "level": tag, "grid": f"{ng}x{ng}", "n_ang": na, "n_seed": ns, "ds_str_RE": dss,
                "Phi_M2_kV": round(e2["phi_static_kV"], 3),
                "Phi_M3_kV": round(e3["phi_coupled_kV"], 3),
                "L_act_RE": round(e3["L_active_RE"], 3),
                "d_sym_M3_vs_prev_RE": round(d_prev, 4) if d_prev is not None else None,
            })
            print(f"  Conv-C1 clk={clk:4.1f} {tag:11s} ({ng:3d}x{ng:3d}): Phi_M2={e2['phi_static_kV']:7.3f}, Phi_M3={e3['phi_coupled_kV']:7.3f} kV, L_act={e3['L_active_RE']:6.3f} R_E")

    # C2: Dynamic spreading ODE convergence simultaneously refining (d_clk, dt, N_s) (tau_rot=15 min, drift)
    conv_dyn = []
    T_15 = 2.0 * 15.0 * 60.0
    for tag, stride, dclk_deg, dt_val, nsg in [
        ("L1_coarse",   4, 10.0, 20.0, 120),
        ("L2_medium",   2,  5.0, 10.0, 180),
        ("L3_baseline", 2,  5.0,  5.0, 240),
        ("L4_beyond",   1,  2.5,  2.5, 480),
    ]:
        ct_c, tb_c = resample_clock_table(clk_tab_73[::stride], tbl_drift_73[::stride], n_s_grid=nsg)
        t_c = np.arange(0.0, T_15 + 0.5 * dt_val, dt_val)
        c_c = 90.0 * (1.0 + np.cos(2.0 * np.pi * t_c / T_15))
        dc = run_dynamic_spreading_from_table(ct_c, tb_c, t_c, c_c, tau_onset_s=60.0, init_fully_active=True)
        h_c = float(-np.trapezoid(dc["phi_dyn_kV"], c_c))
        conv_dyn.append({
            "level": tag, "d_clk_deg": dclk_deg, "dt_s": dt_val, "n_s_grid": nsg,
            "psi_dyn_MWb": round(dc["psi_dyn_MWb"], 4),
            "ratio_dyn_stat": round(dc["flux_ratio_dyn_stat"], 5),
            "hyst_area_kV_deg": round(h_c, 2),
        })
        print(f"  Conv-C2 {tag:11s} (dclk={dclk_deg:4.1f}, dt={dt_val:4.1f}s, Ns={nsg:3d}): Psi_dyn={dc['psi_dyn_MWb']:.4f} MWb, ratio={dc['flux_ratio_dyn_stat']:.5f}, Hyst={h_c:+.2f}")

    # C3: 3D MHD Separator extraction convergence at clk=90 deg, psi=0
    conv_sep = []
    prev_sep = None
    for tag, ds_rk, nsl, lvls in [
        ("L1_coarse",   0.26, 13, (15, 7)),
        ("L2_medium",   0.20, 17, (17, 9, 7)),
        ("L3_baseline", 0.16, 21, (19, 9, 9, 9)),
        ("L4_beyond",   0.10, 29, (21, 11, 11, 11)),
    ]:
        sp = mp.extract_mhd_separator(0.0, B_90, n_slices=nsl, lim_RE=10.5, ds=ds_rk, grid_levels=lvls)
        pts_s = sp["points"]
        Ls = float(np.sum(np.linalg.norm(np.diff(pts_s, axis=0), axis=-1))) if len(pts_s) > 1 else 0.0
        evs = evaluate_curve_exact(mp, pts_s, 0.0, B_90, n_sub=2)
        ds_prev = curve_subsolar_rms_distance(prev_sep, pts_s) if prev_sep is not None else None
        prev_sep = pts_s
        conv_sep.append({
            "level": tag, "ds_rk4": ds_rk, "n_slices": nsl, "levels": list(lvls),
            "L_sep_RE": round(Ls, 3), "max_cell_err_RE": round(sp["max_cell_err_RE"], 4),
            "Phi_sep_static_kV": round(evs["phi_static_kV"], 2),
            "d_vs_prev_RE": round(ds_prev, 4) if ds_prev is not None else None,
        })
        print(f"  Conv-C3 {tag:11s} (ds={ds_rk:.2f}, Nsl={nsl:2d}): L_sep={Ls:6.3f} R_E, err={sp['max_cell_err_RE']:.4f}, Phi={evs['phi_static_kV']:6.2f} kV")

    part6 = {
        "C1_static_grid": conv_static,
        "C2_dynamic_ode": conv_dyn,
        "C3_mhd_separator": conv_sep,
        "elapsed_s": round(time.time() - t6, 2),
    }
    save_json("part6_convergence.json", part6)

    # =========================================================================
    # PART 7: Generate Clean Publication Figures
    # =========================================================================
    print("\n--- PART 7: Generating Summary Figures ---")

    # Fig 1: Dayside magnetopause X-lines (MHD Sep, Max Shear, MdW25, Coupled M3) at clk=135, 90, 45, 15 deg
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.9), sharex=True, sharey=True)
    for ax, clk in zip(axes, [135.0, 90.0, 45.0, 15.0]):
        cd = saved_curves[(0.0, clk)]
        im = ax.pcolormesh(cd["ys"], cd["zs"], cd["E_opt"].T * 1e3, shading="auto", cmap="inferno", vmin=0)
        if len(cd["sep"]) > 1:
            ax.plot(cd["sep"][:, 1], cd["sep"][:, 2], "w-", lw=2.5, label="MHD Separator")
        ax.plot(cd["M1"][:, 1], cd["M1"][:, 2], "c--", lw=1.4, label="Max Shear (Trattner+07)")
        ax.plot(cd["M2"][:, 1], cd["M2"][:, 2], "lime", lw=2.0, ls="-.", label="Static Max-Rate (MdW25)")
        ax.plot(cd["M3"][:, 1], cd["M3"][:, 2], "deepskyblue", lw=2.2, label="Coupled Kinetic (M3)")
        th_c = np.linspace(0, 2 * np.pi, 200)
        ax.plot(12.5 * np.cos(th_c), 12.5 * np.sin(th_c), "w:", lw=0.8)
        ax.set_title(rf"$\theta_{{\rm IMF}} = {clk:.0f}^\circ$ ($\psi=0^\circ$)")
        ax.set_xlabel(r"$Y_{\rm GSM}$ [$R_E$]")
        ax.set_aspect("equal")
        ax.set_xlim(-13, 13); ax.set_ylim(-13, 13)
    axes[0].set_ylabel(r"$Z_{\rm GSM}$ [$R_E$]")
    axes[0].legend(loc="lower left", fontsize=7.5, framealpha=0.85)
    fig.suptitle(r"Dayside Magnetopause Local Rate $E_*$ [mV/m] & Predicted X-Line Loci", fontsize=12, y=0.97)
    fig.subplots_adjust(left=0.05, right=0.99, bottom=0.14, top=0.86, wspace=0.08)
    fig.savefig(FIG_DIR / "fig1_magnetopause_xlines.png", dpi=160)
    plt.close(fig)

    # Fig 2: Voltage vs IMF Clock Angle + Theorem 1 Scale Shutdown + Theorem 2 Beta Path Jump
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    r0 = [r for r in static_rows if r["psi_deg"] == 0.0]
    axes[0].plot([r["clock_deg"] for r in r0], [r["Phi_M2_static_kV"] for r in r0], "o-", label="M2: Static Max-Rate (MdW25)")
    axes[0].plot([r["clock_deg"] for r in r0], [r["Phi_M3_coupled_kV"] for r in r0], "s-", label="M3: Coupled Kinetic (single)")
    axes[0].plot([r["clock_deg"] for r in r0], [r["Phi_M3_dualNS_kV"] for r in r0], "^--", alpha=0.8, label="M3: Dual N+S Lobes")
    axes[0].plot([r["clock_deg"] for r in r0], [r["Phi_M1_coupled_kV"] for r in r0], "x:", label="M1: Max Shear (gated)")
    axes[0].set_xlabel(r"IMF Clock Angle $\theta_{\rm IMF}$ [deg]")
    axes[0].set_ylabel(r"Reconnection Voltage $\Phi$ [kV]")
    axes[0].set_title(r"(a) Net Flux Transfer vs. $\theta_{\rm IMF}$ ($\psi=0^\circ$)")
    axes[0].legend(fontsize=8); axes[0].grid(alpha=0.3)

    for clk in [180.0, 90.0, 45.0, 30.0]:
        sub = sorted([r for r in scale_rows if r["clock_deg"] == clk], key=lambda x: x["R_MP_over_di_sw"])
        # Keep only points down to the exact shutdown threshold (avoid trailing zeros at smaller R/di_sw)
        trow = [t for t in thm1_thresholds_101 if t["clock_deg"] == clk][0]
        sub_vis = [r for r in sub if r["R_MP_over_di_sw"] >= trow["R_MP_over_di_sw_crit"] - 1e-6]
        axes[1].semilogx(
            [r["R_MP_over_di_sw"] for r in sub_vis],
            [r["Phi_M3_over_M3_di1"] for r in sub_vis],
            "o-", ms=4, label=rf"$\theta_{{\rm IMF}}={clk:.0f}^\circ$ (crit {trow['R_MP_over_di_sw_crit']:.2f})"
        )
    axes[1].set_xlabel(r"Kinetic Scale Ratio $R_{\rm MP}/d_{i,\rm sw}$ (Mercury $\leftarrow$ Earth)")
    axes[1].set_ylabel(r"Normalized Voltage $\Phi_{M3} / \Phi_{M3}({\rm Earth})$")
    axes[1].set_title(r"(b) Theorem 1: Finite-Length Shutdown ($L_{\rm supp}=10\,d_i$)")
    axes[1].legend(fontsize=7.5); axes[1].grid(alpha=0.3)

    b45 = [r for r in beta_jump_rows if r["clock_deg"] == 45.0]
    ax2 = axes[2]
    l1 = ax2.plot([r["beta_sh_scale"] for r in b45], [r["d_sym_M2_M3_RE"] for r in b45], "ro-", label=r"$d_{\rm sym}(M_2, M_3)$ [$R_E$]")
    ax2.set_xlabel(r"Magnetosheath $\beta$-Scaling Factor ($\theta_{\rm IMF}=45^\circ$)")
    ax2.set_ylabel(r"X-Line Jump $d_{\rm sym}(M_2, M_3)$ [$R_E$]", color="r")
    ax2_r = ax2.twinx()
    l2 = ax2_r.plot([r["beta_sh_scale"] for r in b45], [r["Phi_M2_kV"] for r in b45], "g--", label=r"$\Phi_{M2}$ [kV]")
    l3 = ax2_r.plot([r["beta_sh_scale"] for r in b45], [r["Phi_M3_kV"] for r in b45], "b^-", label=r"$\Phi_{M3}$ [kV]")
    ax2_r.set_ylabel(r"Voltage $\Phi$ [kV]", color="b")
    lns = l1 + l2 + l3
    ax2.legend(lns, [l.get_label() for l in lns], loc="center right", fontsize=7.5)
    ax2.set_title("(c) Theorem 2: First-Order Subsolar-to-Cusp Jump")
    ax2.grid(alpha=0.3)
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig2_static_and_theorems12.png", dpi=160)
    plt.close(fig)

    # Fig 3: Dynamic Spreading Hysteresis Loop & Theorem 3 / Corollary 3b Step-Response Scaling
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    d15 = saved_hyst_series[("drift_Lcs3di", 15.0)]
    d15a = saved_hyst_series[("alfven_Lcs0p5di", 15.0)]
    axes[0].plot(d15["clock_deg"], d15["phi_M2_kV"], "k:", lw=1.3, label="Static M2 (MdW25)")
    axes[0].plot(d15["clock_deg"], d15["phi_stat_kV"], "k--", lw=1.5, label="Quasi-Static M3")
    axes[0].plot(d15["clock_deg"], d15["phi_dyn_kV"], "r-", lw=2.0, label=r"M4a Drift Cycle 1 ($L_{\rm cs}=3d_i$)")
    if saved_periodic_15 is not None:
        axes[0].plot(saved_periodic_15["clock_deg"], saved_periodic_15["phi_dyn_kV"], "m-.", lw=1.8, label=r"M4a Drift Periodic (C3)")
    axes[0].plot(d15a["clock_deg"], d15a["phi_dyn_kV"], "b-", lw=1.6, alpha=0.85, label=r"M4a Alfvén C1 ($0.5d_i$)")
    axes[0].set_xlabel(r"IMF Clock Angle $\theta_{\rm IMF}(t)$ [deg]")
    axes[0].set_ylabel(r"Reconnection Voltage $\Phi(t)$ [kV]")
    axes[0].set_title(r"(a) Dynamic Hysteresis Loop ($\tau_{\rm rot}=15$ min)")
    axes[0].legend(fontsize=8); axes[0].grid(alpha=0.3)

    for reg, lbl in [("drift_Lcs3di", r"Thick CS Drift ($L_{\rm cs}=3d_i$)"), ("alfven_Lcs0p5di", r"Thin CS Alfvén ($L_{\rm cs}=0.5d_i$)")]:
        sub = [r for r in cyclic_rows if r["regime"] == reg]
        axes[1].semilogx([r["Da_rot"] for r in sub], [r["ratio_dyn_stat"] for r in sub], "o-", label=lbl)
    s_inact = [r for r in sens_dyn_rows if r["branch"] == "strict_max_south"]
    d_drift = [r for r in cyclic_rows if r["regime"] == "drift_Lcs3di"]
    axes[1].semilogx([r["Da_rot"] for r in d_drift], [r["ratio_init_inactive"] for r in s_inact], "s--", color="tab:red", alpha=0.85, label="Drift (Inactive start)")
    v0_base = s_inact[0]["ratio_spreading_off_v0"]
    axes[1].axhline(v0_base, color="tab:gray", ls="--", lw=1.1, label=rf"Spreading off ($v=0$: {v0_base:.3f})")
    axes[1].axhline(1.0, color="k", ls=":", lw=1.0)
    axes[1].set_xlabel(r"Spreading Damköhler Number $\mathrm{Da}_{\rm rot}$")
    axes[1].set_ylabel(r"Cycle Flux Ratio $\Delta\Psi_{\rm dyn}/\Delta\Psi_{\rm stat}$")
    axes[1].set_title("(b) Dynamic Efficiency & Initial-Line Baseline")
    axes[1].legend(fontsize=7.3); axes[1].grid(alpha=0.3)

    Da_line = np.logspace(-1.3, 1.1, 200)
    axes[2].semilogx(Da_line, theorem3_step_flux_ratio(Da_line, 0.10, 0.02), "k-", lw=1.8, label=r"Thm 3 Opt ($\epsilon_s=0.10$)")
    axes[2].semilogx([c["Da_T"] for c in thm3_checks], [c["num_ratio"] for c in thm3_checks], "ko", ms=4.5, label="1D ODE (Balanced)")
    axes[2].semilogx(Da_line, theorem3b_asymmetric_step_flux_ratio(Da_line, 0.10, 0.02, xi0=0.5, eta_e=0.8), "r-", lw=1.6, label=r"Cor 3b Ctr ($\eta_e=0.8$)")
    axes[2].semilogx([c["Da_T"] for c in cor3b_checks], [c["num_ratio_center"] for c in cor3b_checks], "r^", ms=4.5, label="1D ODE (Center)")
    s180 = [r for r in step_rows if r["target_clock_deg"] == 180.0]
    s90 = [r for r in step_rows if r["target_clock_deg"] == 90.0]
    axes[2].semilogx(Da_line, theorem3b_asymmetric_step_flux_ratio(Da_line, s180[0]["eps_supp"], 0.2 * s180[0]["eps_supp"], xi0=0.5, eta_e=0.8), "b--", lw=1.3, label=r"Cor 3b Earth ($\epsilon_s\approx 0.004$)")
    axes[2].semilogx([r["Da_T"] for r in s180], [r["num_3D_ratio"] for r in s180], "bs", ms=4.5, label=r"3D Step ($180^\circ$)")
    axes[2].semilogx([r["Da_T"] for r in s90], [r["num_3D_ratio"] for r in s90], "gd", ms=4.5, label=r"3D Step ($90^\circ$)")
    axes[2].set_xlabel(r"Step Damköhler Number $\mathrm{Da}_T = v_{\rm tot} T / L_{\max}$")
    axes[2].set_ylabel(r"Step Flux Ratio $\Delta\Psi_{\rm dyn}/\Delta\Psi_{\rm stat}$")
    axes[2].set_title("(c) Theorem 3 & Corollary 3b: Step IMF Turnings")
    axes[2].legend(fontsize=6.8, loc="upper left"); axes[2].grid(alpha=0.3)
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig3_dynamic_hysteresis_thm3.png", dpi=160)
    plt.close(fig)

    total_time = time.time() - t_start
    print(f"\n=== PC-002649 MASTER STUDY COMPLETE in {total_time:.1f}s ===")


if __name__ == "__main__":
    main()
