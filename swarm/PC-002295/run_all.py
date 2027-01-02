"""Master reproducible analysis script for PC-002295 (Revised):
Mode identification, core-crust continuum damping bounds, coupled interior-exterior energy/strain
budget, and finite-frequency exterior Alfvén-wave loop-resonance + 3D time-retarded Monte-Carlo
RCS X-ray modulation (with 2-45 keV band, matched-phase reporting, and Q_ext / xi/R sweeps)
for 625 Hz & 1840 Hz magnetar giant-flare QPOs.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/run_all.py
"""

import json
import os
import time
import numpy as np

from interior_modes import (
    build_ns_background,
    compute_1d_crust_overtones,
    solve_uncoupled_crust_modes,
    assemble_2d_fem,
    embed_crust_mode_in_full_star,
    solve_crust_dtn_complex_modes,
    exact_fieldline_core_dtn_resolvent,
    time_domain_ringdown,
    wkb_impedance_damping,
    compute_mode_energetics,
    extract_eigenmode_surface_profile,
    extract_all_window_eigenmodes,
)
from exterior_rcs import (
    solve_dipole_alfven_bvp,
    solve_dipole_alfven_bvp_from_profile,
    compute_exterior_wave_energetics,
    run_time_retarded_rcs_mc_rn,
    run_time_retarded_rcs_mc_spec_rot,
    build_pca_offaxis_weights,
    run_bruteforce_direct_mc,
    rms_with_batch_se,
    verify_tlk02_static_limit,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def pick_best_mode(modes, f_target, prefer_sym=None, max_ang_nodes=None):
    """Select the physical mode closest to f_target matching optional parity/angular filter."""
    cand = modes
    if prefer_sym is not None:
        sub = [m for m in cand if (m["eq_sym"] * prefer_sym > 0.3)]
        if sub:
            cand = sub
    if max_ang_nodes is not None:
        sub = [m for m in cand if m["n_ang_nodes"] <= max_ang_nodes]
        if sub:
            cand = sub
    near = [m for m in cand if abs(m["f_Hz"] - f_target) <= 35.0]
    if near:
        return max(near, key=lambda m: m["tau_damp_s"])
    return min(cand, key=lambda m: abs(m["f_Hz"] - f_target))


def run_part_a():
    t0 = time.time()
    print("================ PART A: INTERIOR CRUST-CORE MODE IDENTIFICATION, DAMPING & ENERGETICS ================")
    mu_fid = 1.64e30
    dr_fid = 1.00

    # 1. Limiting-case tests (exact 1D l=2 radial overtones + 2D B=0 spectrum + CN energy conservation)
    bg0 = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=50, n_crust=48, eps_Xc=0.10)
    ov_1d = compute_1d_crust_overtones(bg0, ell=2, n_max=5)
    f_low, hi_b0, fem_cr0 = solve_uncoupled_crust_modes(bg0, n_theta=48, n_modes=10)
    n1_b0 = min([m for m in hi_b0 if 580 < m["freq_Hz"] < 680 and m["eq_sym"] < -0.5 and m["n_rad"] == 1], key=lambda x: x["freq_Hz"])
    n2_b0 = min([m for m in hi_b0 if 1150 < m["freq_Hz"] < 1450 and m["eq_sym"] < -0.5 and m["n_rad"] == 2], key=lambda x: x["freq_Hz"])
    hi_1840_b0 = min([m for m in hi_b0 if 1700 < m["freq_Hz"] < 2100 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    print(f"B=0 TOV Crust (M=1.4 Msun, R=11.7 km, dr={dr_fid} km, mu_cc={mu_fid:.2e}):")
    print(f"  Exact 1D l=2 radial ladder: " + ", ".join(f"n={x['n_rad']}:{x['freq_Hz']:.2f} Hz" for x in ov_1d))
    print(f"  2D n=0 [Hz]: {np.round(f_low[:8], 2)}")
    print(f"  2D B=0 modes near targets: n=1({n1_b0['freq_Hz']:.2f} Hz), n=2({n2_b0['freq_Hz']:.2f} Hz), n={hi_1840_b0['n_rad']}({hi_1840_b0['freq_Hz']:.2f} Hz)")

    # Energy-conserving Crank-Nicolson test (gamma_core=0 -> E_drift ~ 1e-13)
    bg_cn = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=40, n_crust=24, eps_Xc=0.10)
    _, hi_cn, _ = solve_uncoupled_crust_modes(bg_cn, n_theta=20, n_modes=6)
    n1_cn = min([m for m in hi_cn if 580 < m["freq_Hz"] < 680 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    fem_full = assemble_2d_fem(bg_cn, n_theta=20, B_pole=1.0e15, topology="dipole", f_core=1.0, crust_only=False)
    u1_full = embed_crust_mode_in_full_star(n1_cn["u2d"], fem_full["nr"], bg_cn["i_cc"])
    td_chk = time_domain_ringdown(fem_full, u1_full, dt=5e-5, t_end=0.04, gamma_core=0.0)
    print(f"  Symplectic CN energy drift (B=1e15 G, gamma=0): {td_chk['energy_drift_rel']:.2e}")

    # 2. Convergence Table (+1 size beyond relied 48x48: 20x20, 32x32, 48x48, 64x64)
    print("\n--- Part A Mesh Convergence (B=1.0e15 G, eps_Xc=0.10, dipole f_core=1.0 & expelled f_core=0.12) ---")
    conv_mesh = []
    for n_cr, n_th in [(20, 20), (32, 32), (48, 48), (64, 64)]:
        tc = time.time()
        bg_c = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=n_cr, eps_Xc=0.10)
        res_d, _ = solve_crust_dtn_complex_modes(bg_c, n_theta=n_th, B_pole=1.0e15, topology="dipole", f_core=1.0, target_freqs=(625.0, 1840.0))
        res_e, _ = solve_crust_dtn_complex_modes(bg_c, n_theta=n_th, B_pole=1.0e15, topology="expelled_core", f_core=0.12, target_freqs=(625.0, 1840.0))
        m1_d = pick_best_mode(res_d[0], 625.0, prefer_sym=-1)
        mhi_d = pick_best_mode(res_d[1], 1840.0, prefer_sym=-1)
        m1_e = pick_best_mode(res_e[0], 625.0, prefer_sym=-1)
        mhi_e = pick_best_mode(res_e[1], 1840.0, prefer_sym=-1)
        row = {
            "grid": f"{n_cr}x{n_th}",
            "dip_f1_Hz": m1_d["f_Hz"], "dip_tau1_s": m1_d["tau_damp_s"],
            "dip_fhi_Hz": mhi_d["f_Hz"], "dip_tauhi_s": mhi_d["tau_damp_s"], "dip_nhi_rad": mhi_d["n_rad"],
            "exp_f1_Hz": m1_e["f_Hz"], "exp_tau1_s": m1_e["tau_damp_s"],
            "exp_fhi_Hz": mhi_e["f_Hz"], "exp_tauhi_s": mhi_e["tau_damp_s"], "exp_nhi_rad": mhi_e["n_rad"],
            "time_s": round(time.time() - tc, 2),
        }
        conv_mesh.append(row)
        print(f"  {row['grid']:5s}: dip 625=({row['dip_f1_Hz']:6.2f} Hz, tau={row['dip_tau1_s']:.4f}s), 1840(n={row['dip_nhi_rad']})=({row['dip_fhi_Hz']:7.2f} Hz, tau={row['dip_tauhi_s']:.4f}s) | exp0.12 625=({row['exp_f1_Hz']:6.2f} Hz, tau={row['exp_tau1_s']:.4f}s), 1840=({row['exp_fhi_Hz']:7.2f} Hz, tau={row['exp_tauhi_s']:.4f}s) ({row['time_s']}s)")

    # 3. Cross-Method Verification: Rad-DtN vs Exact 1D-Field-Line Core DtN vs WKB
    print("\n--- Part A 3-Way Cross-Validation (Rad-DtN vs Exact 1D-Field-Line Core DtN vs WKB) ---")
    bg_x = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=50, n_crust=32, eps_Xc=0.10)
    _, hi_x, _ = solve_uncoupled_crust_modes(bg_x, n_theta=32, n_modes=6)
    n1_x = min([m for m in hi_x if 580 < m["freq_Hz"] < 680 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    u1_x = n1_x["u2d"].ravel()
    cross_val = []
    for B_v, fc_v, do_fl in [(5e14, 1.0, False), (1e15, 1.0, True), (2e15, 1.0, True), (1.5e15, 0.12, False)]:
        topo = "dipole" if fc_v == 1.0 else "expelled_core"
        res_m, fem_x = solve_crust_dtn_complex_modes(bg_x, n_theta=32, B_pole=B_v, topology=topo, f_core=fc_v, target_freqs=(625.0,))
        m1 = pick_best_mode(res_m[0], 625.0, prefer_sym=-1)
        wkb = wkb_impedance_damping(bg_x, fem_x["Br"][0], fem_x["th"], m1["f_Hz"], np.array(m1["surf_profile"]))
        fl_res = {}
        if do_fl:
            for ns_c, gc in [(300, 25.0), (500, 25.0), (800, 25.0), (500, 15.0)]:
                r_fl = exact_fieldline_core_dtn_resolvent(bg_x, fem_x, u1_x, B_v, f_core=fc_v, f_center_Hz=m1["f_Hz"], f_halfwidth_Hz=55.0, n_freq=45, gamma_core=gc, n_s_core=ns_c)
                fl_res[f"ns{ns_c}_gc{int(gc)}"] = r_fl
        entry = {
            "B_pole_G": B_v, "f_core": fc_v, "topology": topo,
            "rad_dtn_f_Hz": m1["f_Hz"], "rad_dtn_tau_s": m1["tau_damp_s"],
            "wkb_tau_s": wkb["tau_damp_s"], "fieldline_dtn": fl_res,
        }
        cross_val.append(entry)
        if do_fl:
            print(f"  B={B_v:.1e}, f_core={fc_v}: Rad-DtN={m1['tau_damp_s']:.4f}s | WKB={wkb['tau_damp_s']:.4f}s | FL-DtN(ns300/500/800,gc25)={fl_res['ns300_gc25']['tau_damp_s']:.4f}/{fl_res['ns500_gc25']['tau_damp_s']:.4f}/{fl_res['ns800_gc25']['tau_damp_s']:.4f}s, (gc15)={fl_res['ns500_gc15']['tau_damp_s']:.4f}s")
        else:
            print(f"  B={B_v:.1e}, f_core={fc_v}: Rad-DtN={m1['tau_damp_s']:.4f}s | WKB={wkb['tau_damp_s']:.4f}s (ratio={m1['tau_damp_s']/wkb['tau_damp_s']:.3f})")

    # 4. Full Physics Survey: 4 Magnetic Topologies + 2D Phase Diagram in (B_pole, f_core, eps_Xc) at 48x48
    print("\n--- Part A Phase Diagram: (B_pole, f_core, eps_Xc) & 4 Magnetic Topologies (48x48) ---")
    B_list = [3.0e14, 5.0e14, 1.0e15, 1.5e15, 2.0e15, 3.0e15]
    fc_list = [1.0, 0.50, 0.25, 0.12, 0.06, 0.03]
    exc_list = [0.04, 0.10, 0.30, 1.00]
    bg_48_by_exc = {
        exc: build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=48, eps_Xc=exc)
        for exc in exc_list
    }
    bf_grid = []
    for B_v in B_list:
        for fc_v in fc_list:
            topo = "dipole" if fc_v == 1.0 else "expelled_core"
            res_m, fem_m = solve_crust_dtn_complex_modes(bg_48_by_exc[0.10], n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v, target_freqs=(625.0, 1840.0))
            m1_odd = pick_best_mode(res_m[0], 625.0, prefer_sym=-1)
            m1_evn = pick_best_mode(res_m[0], 625.0, prefer_sym=+1)
            mhi_odd = pick_best_mode(res_m[1], 1840.0, prefer_sym=-1)
            wkb1 = wkb_impedance_damping(bg_48_by_exc[0.10], fem_m["Br"][0], fem_m["th"], m1_odd["f_Hz"], np.array(m1_odd["surf_profile"]))
            bf_grid.append({
                "B_pole_G": B_v, "f_core": fc_v, "eps_Xc": 0.10,
                "f1_odd_Hz": m1_odd["f_Hz"], "tau1_odd_s": m1_odd["tau_damp_s"], "Q1_odd": m1_odd["Q"], "n1_rad": m1_odd["n_rad"],
                "f1_even_Hz": m1_evn["f_Hz"], "tau1_even_s": m1_evn["tau_damp_s"], "Q1_even": m1_evn["Q"],
                "fhi_odd_Hz": mhi_odd["f_Hz"], "tauhi_odd_s": mhi_odd["tau_damp_s"], "Qhi_odd": mhi_odd["Q"], "nhi_rad": mhi_odd["n_rad"],
                "wkb_tau1_s": wkb1["tau_damp_s"],
            })
        s_row = [r["tau1_odd_s"] for r in bf_grid[-len(fc_list):]]
        print(f"  B={B_v:.1e} G (eps_Xc=0.10) tau1_odd across f_core={fc_list}: {[round(x, 3) for x in s_row]} s")

    bexc_grid = []
    for exc in exc_list:
        for B_v in [5e14, 1e15, 1.5e15, 2e15]:
            for fc_v in [1.0, 0.10]:
                topo = "dipole" if fc_v == 1.0 else "expelled_core"
                res_m, _ = solve_crust_dtn_complex_modes(bg_48_by_exc[exc], n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v, target_freqs=(625.0, 1840.0))
                m1 = pick_best_mode(res_m[0], 625.0, prefer_sym=-1)
                mhi = pick_best_mode(res_m[1], 1840.0, prefer_sym=-1)
                B_break_G = 17.23e14 * np.sqrt(exc * mu_fid / 2.09e30)
                bexc_grid.append({
                    "eps_Xc": exc, "B_pole_G": B_v, "f_core": fc_v,
                    "B_break_Gabler18_G": float(B_break_G),
                    "f1_Hz": m1["f_Hz"], "tau1_s": m1["tau_damp_s"], "Q1": m1["Q"],
                    "fhi_Hz": mhi["f_Hz"], "tauhi_s": mhi["tau_damp_s"], "Qhi": mhi["Q"],
                })

    topo_comp = []
    for label, topo, fc_v, qq, btor in [
        ("Core-threading Dipole",             "dipole",                   1.00, 0.0, 0.0),
        ("Expelled-Core Dipole (f=0.12)",     "expelled_core",            0.12, 0.0, 0.0),
        ("Expelled-Core Dipole (f=0.04)",     "expelled_core",            0.04, 0.0, 0.0),
        ("Dipole + Quadrupole (q=0.7)",       "dipole_quadrupole",        1.00, 0.7, 0.0),
        ("Crust-Confined Multipole (f=0.10)", "crust_confined_multipole", 0.10, 1.5, 0.0),
        ("Mixed Poloidal+Toroidal (Btor=2B)", "dipole",                   1.00, 0.0, 2.0),
        ("Expelled + Toroidal (f=0.10,2B)",   "expelled_core",            0.10, 0.0, 2.0),
    ]:
        res_t, _ = solve_crust_dtn_complex_modes(bg_48_by_exc[0.10], n_theta=48, B_pole=1.5e15, topology=topo, f_core=fc_v, q_quad=qq, B_tor_ratio=btor, target_freqs=(625.0, 1840.0))
        m1 = pick_best_mode(res_t[0], 625.0)
        mhi = pick_best_mode(res_t[1], 1840.0)
        row = {
            "label": label, "topology": topo, "f_core": fc_v, "q_quad": qq, "B_tor_ratio": btor,
            "f1_Hz": m1["f_Hz"], "tau1_s": m1["tau_damp_s"], "Q1": m1["Q"], "n1_rad": m1["n_rad"],
            "fhi_Hz": mhi["f_Hz"], "tauhi_s": mhi["tau_damp_s"], "Qhi": mhi["Q"], "nhi_rad": mhi["n_rad"],
            "fhi_over_f1": mhi["f_Hz"] / m1["f_Hz"],
            "tauhi_over_tau1": mhi["tau_damp_s"] / m1["tau_damp_s"],
        }
        topo_comp.append(row)
        print(f"  Topo [{label:34s}]: 625(n={row['n1_rad']})=({row['f1_Hz']:6.1f} Hz, tau={row['tau1_s']:.4f}s, Q={row['Q1']:6.1f}) | 1840(n={row['nhi_rad']})=({row['fhi_Hz']:6.1f} Hz, tau={row['tauhi_s']:.4f}s, Q={row['Qhi']:6.1f})")

    loc_vs_B = []
    for B_loc in [5.0e14, 1.0e15, 1.5e15, 2.0e15, 3.0e15, 5.0e15]:
        res_loc, fem_loc = solve_crust_dtn_complex_modes(bg_48_by_exc[0.10], n_theta=48, B_pole=B_loc, topology="dipole", f_core=1.0, target_freqs=(615.0,))
        th_l = fem_loc["th"]
        cos2_wt = np.cos(th_l) ** 2
        sin3_wt = np.sin(th_l) ** 3
        best_m = max(res_loc[0], key=lambda x: x["tau_damp_s"])
        u_s = np.array(best_m["surf_profile"]) ** 2
        mean_cos2 = float(np.trapezoid(sin3_wt * u_s * cos2_wt, th_l) / (np.trapezoid(sin3_wt * u_s, th_l) + 1e-30))
        loc_vs_B.append({"B_pole_G": B_loc, "f_Hz": best_m["f_Hz"], "tau_s": best_m["tau_damp_s"], "Q": best_m["Q"], "mean_cos2_theta": mean_cos2})
        print(f"  Equatorial localization B={B_loc:.1e} G: f={best_m['f_Hz']:6.1f} Hz, tau={best_m['tau_damp_s']:.4f}s, <cos^2 th>={mean_cos2:.3f}")

    # 5. NEW: Exact Interior Mode Energetics, Core-Drain Power & Crustal Shear Strain Budget (Review Point 3)
    print("\n--- Part A Exact Mode Energetics, Core-Drain Power & Shear Strain Budget (48x48, eps_Xc=0.10) ---")
    energetics = {}
    bg_cal087 = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=0.87, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=48, eps_Xc=0.10)
    for tag, bg_use, B_v, topo, fc_v, tfs in [
        ("dipole_1p5e15_f1p00",          bg_48_by_exc[0.10], 1.5e15, "dipole",        1.00, (625.0, 1840.0)),
        ("dipole_2p0e15_f1p00",          bg_48_by_exc[0.10], 2.0e15, "dipole",        1.00, (625.0, 1840.0)),
        ("expelled_1p5e15_f0p03",        bg_48_by_exc[0.10], 1.5e15, "expelled_core", 0.03, (625.0, 1840.0)),
        ("expelled_2p0e15_f0p02",        bg_48_by_exc[0.10], 2.0e15, "expelled_core", 0.02, (625.0, 1840.0)),
        ("low_ell_eq_1p5e15_dr0p87_f1",  bg_cal087,          1.5e15, "dipole",        1.00, (625.0,)),
        ("low_ell_eq_2p0e15_dr0p87_f1",  bg_cal087,          2.0e15, "dipole",        1.00, (625.0,)),
    ]:
        en = compute_mode_energetics(bg_use, n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v, target_freqs=tfs)
        energetics[tag] = en
        for e in en:
            b6 = e["by_xi"]["6.0e-03"]
            b2 = e["by_xi"]["2.0e-03"]
            b1 = e["by_xi"]["1.0e-03"]
            print(f"  [{tag:28s}] {e['target_Hz']:4.0f} {e['parity']:4s} (n={e['n_rad']},k={e['n_ang_nodes']:2d}): f={e['f_Hz']:6.1f}Hz tau={e['tau_damp_s']:.4f}s fp19={e['fp_ratio_19deg']:.3f} | E(6/2/1e-3)={b6['E_mode_erg']:.2e}/{b2['E_mode_erg']:.2e}/{b1['E_mode_erg']:.2e} erg | P(6e-3)={b6['P_core_erg_s']:.2e} erg/s (dP={e['P_direct_rel_diff']:.1e}) | sig(6e-3)={b6['max_tensor_strain']:.3f}")

    eos_rob = run_part_a_eos_robustness()

    part_a = {
        "fiducial_star": {"M_solar": 1.4, "R_km": 11.7, "dr_crust_km": dr_fid, "mu_cc_erg_cm3": mu_fid, "rho_cc_g_cm3": 1.30e14, "compactness": float(bg0["compactness"]), "ePhi_surf": float(bg0["eP"][-1])},
        "exact_1d_l2_overtones": ov_1d,
        "limiting_B0_modes": {"n0_Hz": [float(x) for x in f_low[:8]], "n1_Hz": n1_b0["freq_Hz"], "n2_Hz": n2_b0["freq_Hz"], "hi_1840_Hz": hi_1840_b0["freq_Hz"], "hi_1840_n_rad": hi_1840_b0["n_rad"]},
        "cn_energy_drift_rel": td_chk["energy_drift_rel"],
        "mesh_convergence": conv_mesh,
        "three_way_cross_validation": cross_val,
        "B_fcore_grid_eps010": bf_grid,
        "B_epsXc_grid": bexc_grid,
        "topology_comparison_1p5e15G": topo_comp,
        "equatorial_localization_vs_B": loc_vs_B,
        "mode_energetics_budget": energetics,
        "eos_mass_robustness": eos_rob,
    }
    json.dump(part_a, open(os.path.join(OUT_DIR, "partA_interior.json"), "w"), indent=2)
    print(f"Part A finished in {time.time() - t0:.1f}s -> {os.path.join(OUT_DIR, 'partA_interior.json')}")
    return part_a


def run_part_a_eos_robustness():
    """Part A EOS & Neutron-Star Mass Robustness Check across 5 calibrated crust models (~625 Hz)."""
    print("\n--- Part A Mass & Crust-EOS Robustness (B_pole = 2.0e15 G, eps_Xc = 0.10, 48x48) ---")
    eos_models = [
        ("Fiducial (1.4M, 11.7km, dr=1.00, rho=1.3e14)", 1.4, 11.7, 1.00, 1.30e14, 1.64e30),
        ("Thin crust (1.4M, 11.7km, dr=0.87, rho=1.3e14)", 1.4, 11.7, 0.87, 1.30e14, 1.64e30),
        ("Heavy NS (1.8M, 12.0km, dr=0.70, mu=0.90e30)", 1.8, 12.0, 0.70, 1.30e14, 0.90e30),
        ("Low rho_cc (1.4M, 11.7km, dr=1.00, rho=0.8e14)", 1.4, 11.7, 1.00, 0.80e14, 1.01e30),
        ("Thick crust (1.4M, 13.0km, dr=1.25, mu=2.56e30)", 1.4, 13.0, 1.25, 1.30e14, 2.56e30),
    ]
    rows = []
    for name, M, R, dr, rh, mu in eos_models:
        bg = build_ns_background(M_solar=M, R_km=R, dr_crust_km=dr, rho_cc=rh, mu_cc=mu, n_core=30, n_crust=48, eps_Xc=0.10)
        res_f1 = compute_mode_energetics(bg, n_theta=48, B_pole=2.0e15, topology="dipole", f_core=1.0, target_freqs=(625.0,))
        res_ex = compute_mode_energetics(bg, n_theta=48, B_pole=2.0e15, topology="expelled_core", f_core=0.02, target_freqs=(625.0,))
        m1 = [x for x in res_f1 if x["parity"] == "odd"][0] if any(x["parity"] == "odd" for x in res_f1) else res_f1[0]
        me = [x for x in res_ex if x["parity"] == "odd"][0] if any(x["parity"] == "odd" for x in res_ex) else res_ex[0]
        row = {
            "label": name, "M_solar": M, "R_km": R, "dr_km": dr, "rho_cc": rh, "mu_cc": mu,
            "f1_Hz": m1["f_Hz"], "f1_tau_s": m1["tau_damp_s"],
            "f1_E_6e3_erg": float(m1["E_unit_erg"] * (6e-3) ** 2),
            "f1_P_core_6e3_erg_s": float(m1["P_core_unit_erg_s"] * (6e-3) ** 2),
            "exp02_f_Hz": me["f_Hz"], "exp02_tau_s": me["tau_damp_s"],
            "exp02_xi_for_1e44": float(np.sqrt(1.0e44 / me["E_unit_erg"])),
            "exp02_sigma_6e3": float(me["sigma_rphi_unit"] * 6e-3),
        }
        rows.append(row)
        print(f"  {name:48s} | f1: tau={row['f1_tau_s']:.4f}s E(6e-3)={row['f1_E_6e3_erg']:.2e} P={row['f1_P_core_6e3_erg_s']:.2e} | exp(.02): tau={row['exp02_tau_s']:.3f}s xi(1e44)={row['exp02_xi_for_1e44']:.2e} sig(6e-3)={row['exp02_sigma_6e3']:.3f}")
    return rows


BAND_NAMES = ["2-25 keV", "2-45 keV", "25-65 keV", "25-100 keV", "100-200 keV"]


def summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, spec_q, e_edges, include_full_profiles=True):
    """Extract matched-phase and band-resolved RMS summary from Radon-Nikodym MC outputs.

    Always quotes ALL 5 bands (2-25, 2-45, 25-65, 25-100, 100-200 keV) at the SAME stated
    rotational phases together with each band's relative flux at that phase:
      - phi_hard_peak (the phase maximizing 100-200 keV flux; phi_rot = 0.542 across all cases)
      - phi_soft_peak (the phase maximizing 2-45 keV flux; phi_rot = 0.958 across all cases)
      - phi_0p042 (leading edge of soft peak; phi_rot = 0.042, rel_flux ~ 0.84 in 2-45 / 25-100 keV)
    plus angle-averaged RMS and per-band best-visible-phase diagnostics (with explicit rot_phase & rel_flux).
    """
    n_rot = br_q.shape[2]
    # Determine canonical matched rotational phase indices from 100-200 keV (ib=4) and 2-45 keV (ib=1)
    flux_hard = br_q[:, 4, :, :].sum(axis=(0, 2))
    flux_soft = br_q[:, 1, :, :].sum(axis=(0, 2))
    ir_hard_pk = int(np.argmax(flux_hard))
    ir_soft_pk = int(np.argmax(flux_soft))
    ir_lead = 0  # phi = 0.042

    out = {
        "n_scat": int(nsc),
        "mean_rres_Rs": {BAND_NAMES[i]: float(rres[i]) for i in range(5)},
        "mean_tau_bundle": {BAND_NAMES[i]: float(mtau[i]) for i in range(5)},
        "mean_dtau_rel": {BAND_NAMES[i]: float(dtau[i]) for i in range(5)},
        "matched_phase_indices": {
            "hard_peak": {"ir": ir_hard_pk, "rot_phase": float((ir_hard_pk + 0.5) / n_rot)},
            "soft_peak": {"ir": ir_soft_pk, "rot_phase": float((ir_soft_pk + 0.5) / n_rot)},
            "leading_edge": {"ir": ir_lead, "rot_phase": float((ir_lead + 0.5) / n_rot)},
        },
        "bands": {},
    }
    for ib, bname in enumerate(BAND_NAMES):
        all_r = rms_with_batch_se(ba_q[:, ib, :])
        flux_rot = br_q[:, ib, :, :].sum(axis=(0, 2))
        fmax = float(flux_rot.max()) if flux_rot.max() > 0 else 1.0
        rot_prof = []
        for ir in range(n_rot):
            rr = rms_with_batch_se(br_q[:, ib, ir, :])
            rr["rot_phase"] = float((ir + 0.5) / n_rot)
            rr["rel_flux"] = float(flux_rot[ir] / fmax)
            rot_prof.append(rr)
        vis = [r for r in rot_prof if r["rel_flux"] >= 0.25]
        best_vis = max(vis, key=lambda x: x["rms1"]) if vis else rot_prof[0]
        b_entry = {
            "angle_avg": all_r,
            "at_hard_peak": rot_prof[ir_hard_pk],
            "at_soft_peak": rot_prof[ir_soft_pk],
            "at_leading_edge": rot_prof[ir_lead],
            "best_visible_phase": best_vis,
        }
        if include_full_profiles:
            b_entry["rot_profile"] = rot_prof
        out["bands"][bname] = b_entry

    if include_full_profiles:
        fine = []
        for ie in range(len(e_edges) - 1):
            c = spec_q[ie]
            tot = float(np.sum(c))
            if tot <= 0:
                continue
            M = len(c)
            ph = (np.arange(M) + 0.5) * (2.0 * np.pi / M)
            c1 = (2.0 / M) * np.sum(c * np.exp(-1j * ph))
            r1 = float(abs(c1) / (np.sqrt(2.0) * (tot / M)))
            fine.append({"E_mid_keV": float(np.sqrt(e_edges[ie] * e_edges[ie + 1])), "flux_rel": tot, "rms1": r1})
        out["fine_spectrum"] = fine
    return out


def run_postflare_twist_beta_section(bg_1p0):
    """Section 10: Post-flare background twist (Delta phi_bg) & fixed pair speed (beta_e)
    sensitivity at energetically viable xi/R_* = 2e-3, evaluated consistently at fixed
    active-bundle rotational phase phi_rot = 0.542 (ir=6) with its exact relative flux.
    """
    print("\n--- Part B Post-Flare Twist & Fixed-beta_e Sensitivity at Viable xi/R_* = 2e-3 (625 Hz ell=3, kT=11, M_pm=2) ---")
    twist_beta_sens = {"twist_Q3": [], "twist_Q10": [], "beta_Q10": [], "eigen_expelled_twist": []}
    for q_tag, q_e in [("twist_Q3", 3.0), ("twist_Q10", 10.0)]:
        bvp_tw = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=2e-3, driver="ell3")
        for tw in [0.05, 0.10, 0.15, 0.25, 0.35, 0.50, 0.80]:
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                1600000, 11.0, 2.0e15, 625.0,
                bvp_tw["R_max_grid"], bvp_tw["u_grid"], bvp_tw["dI_dpsi"].real.copy(), bvp_tw["dI_dpsi"].imag.copy(),
                twist_bg_rad=tw, beta_e=0.72, mult_pair=2.0, seed=808
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            c100 = br_q[:, 4, 6, :]
            r100 = rms_with_batch_se(c100)
            r25 = rms_with_batch_se(br_q[:, 3, 6, :])
            frot100 = br_q[:, 4, :, :].sum(axis=(0, 2))
            relf100 = float(frot100[6] / max(frot100.max(), 1e-30))
            tot = c100.sum(axis=0); fft = np.fft.rfft(tot)
            rms2_100 = float(np.sqrt(2.0) * abs(fft[2]) / (abs(fft[0]) + 1e-30))
            f_ratio = float(ba_q[:, 4, :].sum() / max(ba_q[:, 3, :].sum(), 1e-30))
            row_tw = {
                "twist_bg_rad": tw, "Q_ext": q_e, "rot_phase": 6.5 / 12.0,
                "rel_flux_100_0542": relf100,
                "hp_100_200_rms1": r100["rms1"],
                "hp_100_200_se": r100["se_rms1"],
                "hp_100_200_rms2_2f": rms2_100,
                "hp_25_100_rms1": r25["rms1"],
                "bv_2_45_rms1": sm["bands"]["2-45 keV"]["best_visible_phase"]["rms1"],
                "F100_over_F25": f_ratio,
                "mean_tau_100_200": sm["mean_tau_bundle"]["100-200 keV"],
            }
            twist_beta_sens[q_tag].append(row_tw)
            print(f"  [{q_tag:9s}] tw={tw:4.2f}: 100-200@0.542={100*row_tw['hp_100_200_rms1']:5.2f}+/-{100*row_tw['hp_100_200_se']:.2f}% (F={relf100:.2f}, 2f={100*rms2_100:4.2f}%) | 25-100={100*row_tw['hp_25_100_rms1']:5.2f}% | bv(2-45)={100*row_tw['bv_2_45_rms1']:4.2f}% | F100/F25={f_ratio:.4f}")

    bvp_be = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=2e-3, driver="ell3")
    for be in [0.45, 0.60, 0.72, 0.82, 0.90]:
        sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
            800000, 11.0, 2.0e15, 625.0,
            bvp_be["R_max_grid"], bvp_be["u_grid"], bvp_be["dI_dpsi"].real.copy(), bvp_be["dI_dpsi"].imag.copy(),
            twist_bg_rad=0.50, beta_e=be, mult_pair=2.0, seed=808
        )
        sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
        r100 = rms_with_batch_se(br_q[:, 4, 6, :])
        frot100 = br_q[:, 4, :, :].sum(axis=(0, 2))
        relf100 = float(frot100[6] / max(frot100.max(), 1e-30))
        row_be = {
            "beta_e": be, "rot_phase": 6.5 / 12.0, "rel_flux_100_0542": relf100,
            "hp_100_200_rms1": r100["rms1"],
            "hp_100_200_se": r100["se_rms1"],
            "mean_tau_100_200": sm["mean_tau_bundle"]["100-200 keV"],
        }
        twist_beta_sens["beta_Q10"].append(row_be)
        print(f"  [beta_Q10 ] beta_e={be:4.2f}: 100-200@0.542={100*row_be['hp_100_200_rms1']:4.2f}+/-{100*row_be['hp_100_200_se']:.2f}% (F={relf100:.2f}, tau100={row_be['mean_tau_100_200']:.2f})")

    ep_exp2 = extract_eigenmode_surface_profile(bg_1p0, n_theta=48, B_pole=2.0e15, topology="expelled_core", f_core=0.02,
                                                target_freq=625.0, parity_sgn=-1, E_target_erg=1.0e44)
    for q_e in [3.0, 10.0]:
        bvp_ex = solve_dipole_alfven_bvp_from_profile(ep_exp2["f_Hz"], ep_exp2["th"], ep_exp2["Y_surf"], B_pole=2.0e15, Q_ext=q_e)
        for tw in [0.15, 0.25, 0.50]:
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                1600000, 11.0, 2.0e15, ep_exp2["f_Hz"],
                bvp_ex["R_max_grid"], bvp_ex["u_grid"], bvp_ex["dI_dpsi"].real.copy(), bvp_ex["dI_dpsi"].imag.copy(),
                twist_bg_rad=tw, beta_e=0.72, mult_pair=2.0, seed=303
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            c100 = br_q[:, 4, 6, :]
            r100 = rms_with_batch_se(c100)
            frot100 = br_q[:, 4, :, :].sum(axis=(0, 2))
            relf100 = float(frot100[6] / max(frot100.max(), 1e-30))
            tot = c100.sum(axis=0); fft = np.fft.rfft(tot)
            rms2_100 = float(np.sqrt(2.0) * abs(fft[2]) / (abs(fft[0]) + 1e-30))
            er = {
                "Q_ext": q_e, "twist_bg_rad": tw, "E_mode_erg": 1.0e44,
                "rot_phase": 6.5 / 12.0, "rel_flux_100_0542": relf100,
                "hp_100_200_rms1": r100["rms1"],
                "hp_100_200_se": r100["se_rms1"],
                "hp_100_200_rms2_2f": rms2_100,
                "bv_2_45_rms1": sm["bands"]["2-45 keV"]["best_visible_phase"]["rms1"],
            }
            twist_beta_sens["eigen_expelled_twist"].append(er)
            print(f"  [Eigen1e44] Q={q_e:2.0f} tw={tw:4.2f}: 100-200@0.542={100*er['hp_100_200_rms1']:5.2f}+/-{100*er['hp_100_200_se']:.2f}% (F={relf100:.2f}, 2f={100*rms2_100:4.2f}%) | bv(2-45)={100*er['bv_2_45_rms1']:4.2f}%")
    return twist_beta_sens


def run_lowtwist_1840_pca_section(bg_1p0=None):
    """Joint low-twist (0.15-0.25-0.50 rad) x Q_ext (3, 10) check for 1840 Hz hard band &
    off-axis RXTE PCA at viable xi/R_* = 2e-3 (plus exact Part A expelled-core 620.0 Hz eigenmode at E=1e44 erg),
    evaluated at N_ph = 1.6e6 photons for tight consistency across all tables.
    """
    print("\n--- Part B Joint Twist x Q_ext Check for 1840 Hz & Off-Axis RXTE PCA (viable xi/R_* = 2e-3, N_ph=1.6e6) ---")
    out = {"r1840_twist": [], "lowtwist_pca": [], "eigen_expelled_pca": []}
    for q_e in [3.0, 10.0]:
        bvp18 = solve_dipole_alfven_bvp(1840.0, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=2e-3, driver="ell2")
        for tw in [0.15, 0.25, 0.50]:
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                800000, 7.5, 2.0e15, 1840.0,
                bvp18["R_max_grid"], bvp18["u_grid"], bvp18["dI_dpsi"].real.copy(), bvp18["dI_dpsi"].imag.copy(),
                twist_bg_rad=tw, beta_e=0.72, mult_pair=2.0, seed=808
            )
            r100 = rms_with_batch_se(br_q[:, 4, 6, :])
            r25 = rms_with_batch_se(br_q[:, 3, 6, :])
            tot = br_q[:, 4, 6, :].sum(axis=0); fft = np.fft.rfft(tot)
            rms2 = float(np.sqrt(2.0) * abs(fft[2]) / (abs(fft[0]) + 1e-30))
            frot100 = br_q[:, 4, :, :].sum(axis=(0, 2)); relf = float(frot100[6] / max(frot100.max(), 1e-30))
            row = {
                "Q_ext": q_e, "twist_bg_rad": tw, "rel_flux_100_0542": relf,
                "hp_100_200_rms1": r100["rms1"], "hp_100_200_se": r100["se_rms1"],
                "hp_100_200_rms2_2f": rms2, "hp_25_100_rms1": r25["rms1"],
            }
            out["r1840_twist"].append(row)
            print(f"  1840 (kT=7.5, xi=2e-3) Q={q_e:2.0f} tw={tw:4.2f}: 100-200={100*r100['rms1']:5.2f}+/-{100*r100['se_rms1']:.2f}% (2f={100*rms2:4.2f}%) | 25-100={100*r25['rms1']:5.2f}%")

    for tag, f_hz, drv in [("625_ell3", 625.0, "ell3"), ("1840_ell2", 1840.0, "ell2")]:
        for q_e in [3.0, 10.0]:
            bvp_p = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=2e-3, driver=drv)
            for tw in [0.15, 0.25, 0.50]:
                sr, ee_p = run_time_retarded_rcs_mc_spec_rot(
                    1600000, 4.5, 2.0e15, f_hz,
                    bvp_p["R_max_grid"], bvp_p["u_grid"], bvp_p["dI_dpsi"].real.copy(), bvp_p["dI_dpsi"].imag.copy(),
                    twist_bg_rad=tw, beta_e=0.72, mult_pair=2.0, seed=303
                )
                Emid = np.sqrt(ee_p[:-1] * ee_p[1:])
                for sig_al in [0.0, 1.0, 2.5, 5.0]:
                    w45, wall, Erec = build_pca_offaxis_weights(Emid, sigma_al=sig_al)
                    c45 = np.einsum("e,berq->brq", w45, sr)
                    spec_all = sr.sum(axis=(0, 2, 3)) * wall
                    E_pk = float(Erec[int(np.argmax(spec_all))])
                    frac_hi = float(np.sum((sr.sum(axis=(0, 2, 3)) * w45)[Emid >= 45.0]) / max(np.sum(sr.sum(axis=(0, 2, 3)) * w45), 1e-30))
                    frot = c45.sum(axis=(0, 2)); fmax = float(frot.max())
                    r54 = rms_with_batch_se(c45[:, 6, :])
                    rwin = rms_with_batch_se(c45[:, 5:8, :].sum(axis=1))
                    vis = []
                    for ir in range(12):
                        if frot[ir] / fmax >= 0.25:
                            rr = rms_with_batch_se(c45[:, ir, :])
                            rr["rot_phase"] = (ir + 0.5) / 12.0; rr["rel_flux"] = float(frot[ir] / fmax)
                            vis.append(rr)
                    bv = max(vis, key=lambda x: x["rms1"])
                    pr = {
                        "mode": tag, "Q_ext": q_e, "twist_bg_rad": tw, "sigma_Al_g_cm2": sig_al,
                        "E_rec_peak_keV": E_pk, "frac_from_Einc_ge_45keV": frac_hi,
                        "hp_0542_rms1": r54["rms1"], "hp_0542_se": r54["se_rms1"], "hp_0542_rms2_2f": r54["rms2"],
                        "hp_0542_rel_flux": float(frot[6] / fmax),
                        "win025_rms1": rwin["rms1"], "win025_se": rwin["se_rms1"], "win025_rms2_2f": rwin["rms2"],
                        "best_vis_rms1": bv["rms1"], "best_vis_se": bv["se_rms1"], "best_vis_rms2_2f": bv["rms2"],
                        "best_vis_rot_phase": bv["rot_phase"], "best_vis_rel_flux": bv["rel_flux"],
                    }
                    out["lowtwist_pca"].append(pr)
                    if sig_al in (1.0, 2.5):
                        print(f"  PCA {tag:9s} kT=4.5 xi=2e-3 Q={q_e:2.0f} tw={tw:.2f} Al={sig_al:.1f}: @0.542={100*pr['hp_0542_rms1']:5.2f}+/-{100*pr['hp_0542_se']:.2f}% (F={pr['hp_0542_rel_flux']:.2f}) | bv={100*pr['best_vis_rms1']:5.2f}+/-{100*pr['best_vis_se']:.2f}%")

    if bg_1p0 is not None:
        ep_exp = extract_eigenmode_surface_profile(bg_1p0, n_theta=48, B_pole=2.0e15, topology="expelled_core", f_core=0.02,
                                                   target_freq=625.0, parity_sgn=-1, E_target_erg=1.0e44)
        for q_e in [3.0, 10.0]:
            bvp_ex = solve_dipole_alfven_bvp_from_profile(ep_exp["f_Hz"], ep_exp["th"], ep_exp["Y_surf"], B_pole=2.0e15, Q_ext=q_e)
            for tw in [0.15, 0.25, 0.50]:
                sr, ee_p = run_time_retarded_rcs_mc_spec_rot(
                    1600000, 4.5, 2.0e15, ep_exp["f_Hz"],
                    bvp_ex["R_max_grid"], bvp_ex["u_grid"], bvp_ex["dI_dpsi"].real.copy(), bvp_ex["dI_dpsi"].imag.copy(),
                    twist_bg_rad=tw, beta_e=0.72, mult_pair=2.0, seed=303
                )
                Emid = np.sqrt(ee_p[:-1] * ee_p[1:])
                for sig_al in [0.0, 1.0, 2.5, 5.0]:
                    w45, wall, Erec = build_pca_offaxis_weights(Emid, sigma_al=sig_al)
                    c45 = np.einsum("e,berq->brq", w45, sr)
                    frot = c45.sum(axis=(0, 2)); fmax = float(frot.max())
                    r54 = rms_with_batch_se(c45[:, 6, :])
                    vis = []
                    for ir in range(12):
                        if frot[ir] / fmax >= 0.25:
                            rr = rms_with_batch_se(c45[:, ir, :])
                            rr["rot_phase"] = (ir + 0.5) / 12.0; rr["rel_flux"] = float(frot[ir] / fmax)
                            vis.append(rr)
                    bv = max(vis, key=lambda x: x["rms1"])
                    er = {
                        "mode": "625_exp2e15_odd_1e44", "f_Hz": ep_exp["f_Hz"], "Q_ext": q_e,
                        "twist_bg_rad": tw, "sigma_Al_g_cm2": sig_al,
                        "hp_0542_rms1": r54["rms1"], "hp_0542_se": r54["se_rms1"], "hp_0542_rel_flux": float(frot[6] / fmax),
                        "best_vis_rms1": bv["rms1"], "best_vis_se": bv["se_rms1"],
                        "best_vis_rot_phase": bv["rot_phase"], "best_vis_rel_flux": bv["rel_flux"],
                    }
                    out["eigen_expelled_pca"].append(er)
                    if sig_al in (1.0, 2.5):
                        print(f"  PCA Eigen1e44 kT=4.5 Q={q_e:2.0f} tw={tw:.2f} Al={sig_al:.1f}: @0.542={100*er['hp_0542_rms1']:5.2f}+/-{100*er['hp_0542_se']:.2f}% (F={er['hp_0542_rel_flux']:.2f}) | bv={100*er['best_vis_rms1']:5.2f}+/-{100*er['best_vis_se']:.2f}%")
    return out


def run_geometry_robustness_section():
    """Viewing-angle (i, alpha), bundle-width (Delta phi_hw), and fireball-radius (Delta theta_fb)
    robustness check for 625 Hz ell=3 (Q_ext=10, kT=11 keV, M_pm=2, twist_bg=0.50) at xi/R_*=6e-3 & 2e-3.
    """
    print("\n--- Part B Viewing, Bundle-Width & Fireball-Size Geometry Robustness (625 Hz ell=3, Q=10, kT=11) ---")
    geoms = [
        ("Fiducial (i=65,a=45,hw=1.0,fb=28)",     65.0, 45.0, 1.0,   28.0),
        ("High-obliq (i=80,a=70,hw=1.0,fb=28)",   80.0, 70.0, 1.0,   28.0),
        ("Low-obliq (i=45,a=30,hw=1.0,fb=28)",    45.0, 30.0, 1.0,   28.0),
        ("Narrow bundle (i=65,a=45,hw=0.5,fb=28)",65.0, 45.0, 0.5,   28.0),
        ("Axisym bundle (i=65,a=45,hw=pi,fb=28)", 65.0, 45.0, np.pi, 28.0),
        ("Compact FB (i=65,a=45,hw=1.0,fb=15)",   65.0, 45.0, 1.0,   15.0),
    ]
    out = {}
    for xi_tag, xi_v in [("xi6e-3", 6e-3), ("xi2e-3", 2e-3)]:
        bvp = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=xi_v, driver="ell3")
        rows = []
        for name, inc, alp, hw, fbr in geoms:
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                800000, 11.0, 2.0e15, 625.0,
                bvp["R_max_grid"], bvp["u_grid"], bvp["dI_dpsi"].real.copy(), bvp["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0,
                bundle_phi0=0.35, bundle_halfwidth_rad=hw, fireball_th_deg=55.0, fireball_rad_deg=fbr, fireball_r_rs=1.35,
                inc_obs_deg=inc, alpha_mag_deg=alp, seed=606
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            hp100 = sm["bands"]["100-200 keV"]["at_hard_peak"]
            bv100 = sm["bands"]["100-200 keV"]["best_visible_phase"]
            bv245 = sm["bands"]["2-45 keV"]["best_visible_phase"]
            avg100 = sm["bands"]["100-200 keV"]["angle_avg"]
            row = {
                "label": name, "inc_deg": inc, "alpha_deg": alp, "bundle_hw_rad": float(hw), "fb_rad_deg": fbr,
                "hp_100_200_rms1": hp100["rms1"], "hp_100_200_se": hp100["se_rms1"], "hp_rot_phase": hp100["rot_phase"],
                "bv_100_200_rms1": bv100["rms1"], "bv_100_200_se": bv100["se_rms1"],
                "avg_100_200_rms1": avg100["rms1"],
                "bv_2_45_rms1": bv245["rms1"], "bv_2_45_rot_phase": bv245["rot_phase"], "bv_2_45_rel_flux": bv245["rel_flux"],
            }
            rows.append(row)
            print(f"  [{xi_tag}] {name:40s} | bv100={100*row['bv_100_200_rms1']:5.2f}% avg100={100*row['avg_100_200_rms1']:4.2f}% bv(2-45)={100*row['bv_2_45_rms1']:4.2f}%")
        out[xi_tag] = rows
    return out


def run_part_b(part_a=None):
    t0 = time.time()
    print("\n================ PART B: EXTERIOR ALFVÉN LOOP RESONANCE, Q_ext & 3D TIME-RETARDED RCS ================")
    tlk = verify_tlk02_static_limit()
    print(f"TLK02 analytic test: tau={tlk['tau_tlk02_num']:.6f} vs exact pi/12={tlk['tau_tlk02_exact']:.6f} (rel err {tlk['rel_err']:.2e})")

    bvp_static_l2 = solve_dipole_alfven_bvp(0.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=5e-3, driver="ell2")
    bvp_static_l3 = solve_dipole_alfven_bvp(0.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=5e-3, driver="ell3")
    print(f"Static omega->0 parity test: max|dB/B0|(ell2)={bvp_static_l2['dBphi_max_over_B0'].max():.4e}, max|dB/B0|(ell3)={bvp_static_l3['dBphi_max_over_B0'].max():.4e}")

    # 1. BVP grid convergence (64x60, 128x120, 256x240)
    bvp_conv = []
    for nsh, ns in [(64, 60), (128, 120), (256, 240)]:
        rg = np.geomspace(1.4, 28.0, nsh)
        b6 = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, R_max_grid=rg, n_s=ns, Q_ext=10.0, xi_surf_over_R=5e-3, driver="ell3")
        b18 = solve_dipole_alfven_bvp(1840.0, B_pole=2.0e15, R_max_grid=rg, n_s=ns, Q_ext=10.0, xi_surf_over_R=5e-3, driver="ell2")
        pk6 = int(np.argmax(b6["dBphi_max_over_B0"]))
        pk18 = int(np.argmax(b18["dBphi_max_over_B0"]))
        row = {
            "bvp_grid": f"{nsh}x{ns}",
            "f625_Rres_Rs": float(b6["R_max_grid"][pk6]), "f625_max_dB": float(b6["dBphi_max_over_B0"][pk6]),
            "f1840_Rres_Rs": float(b18["R_max_grid"][pk18]), "f1840_max_dB": float(b18["dBphi_max_over_B0"][pk18]),
        }
        bvp_conv.append(row)
        print(f"  BVP conv {row['bvp_grid']:7s}: 625Hz(ell3) R_res={row['f625_Rres_Rs']:.2f} R_* max|dB/B0|={row['f625_max_dB']:.5f} | 1840Hz(ell2) R_res={row['f1840_Rres_Rs']:.2f} R_* max|dB/B0|={row['f1840_max_dB']:.5f}")

    # Store Alfvén resonance curves for plotting
    bvp_spectra = {}
    for name, f_hz, drv in [
        ("625_ell2", 625.0, "ell2"), ("625_ell3", 625.0, "ell3"), ("625_loc", 625.0, "localized"),
        ("1840_ell2", 1840.0, "ell2"), ("1840_ell3", 1840.0, "ell3"), ("1840_loc", 1840.0, "localized"),
        ("static_ell2", 0.0, "ell2"),
    ]:
        b = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=5e-3, driver=drv)
        bvp_spectra[name] = {
            "R_max_Rs": b["R_max_grid"].tolist(),
            "L_loop_Rs": b["L_loop_Rs"].tolist(),
            "dBphi_max_over_B0": b["dBphi_max_over_B0"].tolist(),
            "max_abs_Jwave": np.max(np.abs(b["dI_dpsi"]), axis=1).tolist(),
        }

    # 2. NEW: Exterior Wave Energetics & Surface Poynting Power Budget (Review Point 3)
    print("\n--- Part B Exterior Alfvén Wave Energy & Surface Poynting Power (B_pole=2e15 G) ---")
    ext_energetics = []
    for f_hz, drv in [(625.0, "ell3"), (1840.0, "ell2")]:
        for q_e in [1.0, 2.0, 3.0, 5.0, 10.0, 20.0]:
            for xi_r in [1.0e-3, 2.0e-3, 3.0e-3, 6.0e-3]:
                bvp_e = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=xi_r, driver=drv)
                ee_row = compute_exterior_wave_energetics(bvp_e, B_pole=2.0e15, bundle_halfwidth_rad=1.0)
                ext_energetics.append(ee_row)
                if xi_r == 6.0e-3 and q_e in (3.0, 5.0, 10.0, 20.0):
                    print(f"  f={f_hz:4.0f} {drv:4s} Q={q_e:4.1f} xi=6e-3: max|dB/B0|={ee_row['max_dB_over_B0']:.3f} | E_ext(full/bndl)={ee_row['E_ext_axisym_erg']:.2e}/{ee_row['E_ext_bundle_erg']:.2e} erg | P_poynt(full/bndl)={ee_row['P_poynt_axisym_erg_s']:.2e}/{ee_row['P_poynt_bundle_erg_s']:.2e} erg/s (bal={ee_row['P_balance_rel_diff']:.2e})")

    # 3. Monte-Carlo Convergence Table (1e5, 4e5, 1.6e6, 3.2e6 photons)
    print("\n--- Part B Monte-Carlo Convergence (625 Hz ell=3, kT=11 keV, mult_pair=2.0, xi/R=6e-3, Q_ext=10, LT=ON) ---")
    bvp_conv_mc = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=6e-3, driver="ell3")
    mc_conv = []
    for nph in [100000, 400000, 1600000, 3200000]:
        tm = time.time()
        sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
            nph, 11.0, 2.0e15, 625.0,
            bvp_conv_mc["R_max_grid"], bvp_conv_mc["u_grid"],
            bvp_conv_mc["dI_dpsi"].real.copy(), bvp_conv_mc["dI_dpsi"].imag.copy(),
            twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0,
            bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
            fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
            enable_light_travel=True, n_qpo_phase=16, n_rot_phase=12,
            inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=202
        )
        sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
        row = {
            "n_photons": nph,
            "rms_2_45_hp": sm["bands"]["2-45 keV"]["at_hard_peak"]["rms1"],
            "se_2_45_hp": sm["bands"]["2-45 keV"]["at_hard_peak"]["se_rms1"],
            "rms_25_100_hp": sm["bands"]["25-100 keV"]["at_hard_peak"]["rms1"],
            "se_25_100_hp": sm["bands"]["25-100 keV"]["at_hard_peak"]["se_rms1"],
            "rms_100_200_avg": sm["bands"]["100-200 keV"]["angle_avg"]["rms1"],
            "se_100_200_avg": sm["bands"]["100-200 keV"]["angle_avg"]["se_rms1"],
            "rms_100_200_hp": sm["bands"]["100-200 keV"]["at_hard_peak"]["rms1"],
            "se_100_200_hp": sm["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"],
            "rms_25_100_peak_vis": sm["bands"]["25-100 keV"]["best_visible_phase"]["rms1"],
            "se_25_100_peak_vis": sm["bands"]["25-100 keV"]["best_visible_phase"]["se_rms1"],
            "rms_100_200_peak_vis": sm["bands"]["100-200 keV"]["best_visible_phase"]["rms1"],
            "se_100_200_peak_vis": sm["bands"]["100-200 keV"]["best_visible_phase"]["se_rms1"],
            "time_s": round(time.time() - tm, 2),
        }
        mc_conv.append(row)
        print(f"  N_ph={nph:7d}: @phi=0.542 [2-45={100*row['rms_2_45_hp']:.2f}%, 25-100={100*row['rms_25_100_hp']:.2f}%, 100-200={100*row['rms_100_200_hp']:.2f}+/-{100*row['se_100_200_hp']:.2f}%] | 100-200 avg={100*row['rms_100_200_avg']:.2f}+/-{100*row['se_100_200_avg']:.2f}% ({row['time_s']}s)")

    # 4. Main Science Suite at N_ph = 1.6e6 photons (all 5 bands, matched rotational phases!)
    print("\n--- Part B Main Science Suite (N_ph = 1.6e6, Q_ext=10, xi/R=6e-3 benchmark + xi/R=2e-3 viable) ---")
    science_cases = [
        ("zero_wave_control",        625.0,  "ell3",      0.0,    10.0, 11.0, 2.0, True),
        ("static_f0_ell2_hot11",     0.0,    "ell2",      6e-3,   10.0, 11.0, 2.0, False),
        ("625_ell3_hot11_LTon",      625.0,  "ell3",      6e-3,   10.0, 11.0, 2.0, True),
        ("625_ell3_hot11_LToff",     625.0,  "ell3",      6e-3,   10.0, 11.0, 2.0, False),
        ("625_ell3_mid7p5_LTon",     625.0,  "ell3",      6e-3,   10.0,  7.5, 2.0, True),
        ("625_ell3_cool4p5_LTon",    625.0,  "ell3",      6e-3,   10.0,  4.5, 2.0, True),
        ("625_ell2_hot11_LTon",      625.0,  "ell2",      6e-3,   10.0, 11.0, 2.0, True),
        ("625_loc_hot11_LTon",       625.0,  "localized", 6e-3,   10.0, 11.0, 2.0, True),
        ("1840_ell2_mid7p5_LTon",   1840.0,  "ell2",      6e-3,   10.0,  7.5, 2.0, True),
        ("1840_ell2_mid7p5_LToff",  1840.0,  "ell2",      6e-3,   10.0,  7.5, 2.0, False),
        ("1840_ell2_cool4p5_LTon",  1840.0,  "ell2",      6e-3,   10.0,  4.5, 2.0, True),
        ("1840_ell2_cool4p5_LToff", 1840.0,  "ell2",      6e-3,   10.0,  4.5, 2.0, False),
        ("1840_loc_mid7p5_LTon",    1840.0,  "localized", 6e-3,   10.0,  7.5, 2.0, True),
        ("1840_loc_mid7p5_LToff",   1840.0,  "localized", 6e-3,   10.0,  7.5, 2.0, False),
    ]
    sci_results = {}
    for key, f_hz, drv, xi_r, q_e, kT, mp, lt in science_cases:
        bvp = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=max(xi_r, 1e-12), driver=drv)
        dIr = np.zeros_like(bvp["dI_dpsi"].real) if xi_r == 0.0 else bvp["dI_dpsi"].real.copy()
        dIi = np.zeros_like(bvp["dI_dpsi"].imag) if xi_r == 0.0 else bvp["dI_dpsi"].imag.copy()
        sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
            1600000, kT, 2.0e15, f_hz,
            bvp["R_max_grid"], bvp["u_grid"], dIr, dIi,
            twist_bg_rad=0.5, beta_e=0.72, mult_pair=mp,
            bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
            fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
            enable_light_travel=lt, n_qpo_phase=16, n_rot_phase=12,
            inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=303
        )
        sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=True)
        sm["params"] = {"f_Hz": f_hz, "driver": drv, "xi_over_R": xi_r, "Q_ext": q_e, "kT_keV": kT, "mult_pair": mp, "LT_on": lt}
        sci_results[key] = sm
        hp = sm["matched_phase_indices"]["hard_peak"]["rot_phase"]
        r2_45_hp = sm["bands"]["2-45 keV"]["at_hard_peak"]
        r25_hp = sm["bands"]["25-100 keV"]["at_hard_peak"]
        r100_hp = sm["bands"]["100-200 keV"]["at_hard_peak"]
        r2_45_bv = sm["bands"]["2-45 keV"]["best_visible_phase"]
        print(f"  [{key:24s}] @phi={hp:.3f}: 2-45={100*r2_45_hp['rms1']:4.2f}%(F={r2_45_hp['rel_flux']:.2f}) | 25-100={100*r25_hp['rms1']:5.2f}%(F={r25_hp['rel_flux']:.2f}) | 100-200={100*r100_hp['rms1']:5.2f}+/-{100*r100_hp['se_rms1']:.2f}%(F={r100_hp['rel_flux']:.2f}) || 2-45 best-vis={100*r2_45_bv['rms1']:4.2f}%(phi={r2_45_bv['rot_phase']:.3f},F={r2_45_bv['rel_flux']:.2f})")

    # 5. NEW: Dedicated Q_ext Sensitivity Sweep (Review Point 2: Q_ext in {1, 2, 3, 5, 10, 20})
    print("\n--- Part B Q_ext Sensitivity Sweep (Q_ext in {1, 2, 3, 5, 10, 20}) ---")
    qext_cases = [
        ("625_ell3_hot11_xi6e-3",        625.0,  "ell3", 6e-3, 11.0, True,  1600000),
        ("625_ell3_hot11_xi2e-3",        625.0,  "ell3", 2e-3, 11.0, True,  1600000),
        ("625_ell3_cool4p5_xi6e-3",      625.0,  "ell3", 6e-3,  4.5, True,  1600000),
        ("1840_ell2_mid7p5_xi6e-3",     1840.0,  "ell2", 6e-3,  7.5, True,  1600000),
        ("1840_ell2_mid7p5_xi6e-3_noLT",1840.0,  "ell2", 6e-3,  7.5, False,  800000),
        ("1840_ell2_mid7p5_xi2e-3",     1840.0,  "ell2", 2e-3,  7.5, True,   800000),
    ]
    qext_sweep = {}
    for tag, f_hz, drv, xi_r, kT, lt, nph in qext_cases:
        rows = []
        print(f"  -- {tag} (N_ph={nph}) --")
        for q_e in [1.0, 2.0, 3.0, 5.0, 10.0, 20.0]:
            bvp = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=xi_r, driver=drv)
            ex = compute_exterior_wave_energetics(bvp, B_pole=2.0e15, bundle_halfwidth_rad=1.0)
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                nph, kT, 2.0e15, f_hz,
                bvp["R_max_grid"], bvp["u_grid"], bvp["dI_dpsi"].real.copy(), bvp["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0,
                bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
                fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
                enable_light_travel=lt, n_qpo_phase=16, n_rot_phase=12,
                inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=303
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            sm["Q_ext"] = q_e
            sm["max_dB_over_B0"] = ex["max_dB_over_B0"]
            sm["max_J_wave"] = ex["max_J_wave"]
            sm["E_ext_axisym_erg"] = ex["E_ext_axisym_erg"]
            sm["P_poynt_axisym_erg_s"] = ex["P_poynt_axisym_erg_s"]
            rows.append(sm)
            hp245 = sm["bands"]["2-45 keV"]["at_hard_peak"]
            hp25 = sm["bands"]["25-100 keV"]["at_hard_peak"]
            hp100 = sm["bands"]["100-200 keV"]["at_hard_peak"]
            sp100 = sm["bands"]["100-200 keV"]["at_soft_peak"]
            bv100 = sm["bands"]["100-200 keV"]["best_visible_phase"]
            bv25 = sm["bands"]["25-100 keV"]["best_visible_phase"]
            print(f"    Q={q_e:4.1f} (|dB/B0|={ex['max_dB_over_B0']:.3f}): @phi=0.542 [2-45={100*hp245['rms1']:4.2f}%, 25-100={100*hp25['rms1']:5.2f}+/-{100*hp25['se_rms1']:.2f}%, 100-200={100*hp100['rms1']:5.2f}+/-{100*hp100['se_rms1']:.2f}%] | @phi=0.958 100-200={100*sp100['rms1']:5.2f}% | best-vis(25-100/100-200)={100*bv25['rms1']:5.2f}/{100*bv100['rms1']:5.2f}%")
        qext_sweep[tag] = rows

    # 6. Amplitude Scaling Sweep xi/R in {1e-3, 2e-3, 3e-3, 6e-3, 1.0e-2, 1.5e-2} at Q_ext=10 AND Q_ext=3 (plus M_pm=1.0)
    print("\n--- Part B Crustal Amplitude Scaling Sweep (N_ph = 8e5, Q_ext=10 & Q_ext=3, M_pm=2.0 & 1.0) ---")
    amp_sweep = []
    for xi_r in [1e-3, 2e-3, 3e-3, 6e-3, 1.0e-2, 1.5e-2]:
        row = {"xi_over_R": xi_r, "xi_meters": xi_r * 11700.0}
        for tag, f_hz, drv, q_e, kT_s, mp_s, lt in [
            ("res625_ell3_hot11_Q10",    625.0,  "ell3", 10.0, 11.0, 2.0, True),
            ("res625_ell3_hot11_Q3",     625.0,  "ell3",  3.0, 11.0, 2.0, True),
            ("res625_ell3_hot11_Q10_M1", 625.0,  "ell3", 10.0, 11.0, 1.0, True),
            ("res625_ell3_cool4p5_Q10",  625.0,  "ell3", 10.0,  4.5, 2.0, True),
            ("res1840_ell2_mid7p5_Q10", 1840.0,  "ell2", 10.0,  7.5, 2.0, True),
            ("res1840_ell2_mid7p5_Q3",  1840.0,  "ell2",  3.0,  7.5, 2.0, True),
            ("static_ell2_hot11",          0.0,  "ell2", 10.0, 11.0, 2.0, False),
        ]:
            bvp = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=q_e, xi_surf_over_R=xi_r, driver=drv)
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                800000, kT_s, 2.0e15, f_hz,
                bvp["R_max_grid"], bvp["u_grid"], bvp["dI_dpsi"].real.copy(), bvp["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=mp_s,
                bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
                fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
                enable_light_travel=lt, n_qpo_phase=16, n_rot_phase=12,
                inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=404
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            row[tag] = {
                "max_dB_over_B0": float(np.max(bvp["dBphi_max_over_B0"])),
                "at_hard_peak": {
                    b: {
                        "rms1": sm["bands"][b]["at_hard_peak"]["rms1"],
                        "se_rms1": sm["bands"][b]["at_hard_peak"]["se_rms1"],
                        "rms_tot": sm["bands"][b]["at_hard_peak"]["rms_tot"],
                        "rel_flux": sm["bands"][b]["at_hard_peak"]["rel_flux"],
                    } for b in ("2-45 keV", "25-100 keV", "100-200 keV")
                },
                "best_vis_2_45": sm["bands"]["2-45 keV"]["best_visible_phase"]["rms1"],
                "best_vis_25_100": sm["bands"]["25-100 keV"]["best_visible_phase"]["rms1"],
                "best_vis_100_200": sm["bands"]["100-200 keV"]["best_visible_phase"]["rms1"],
                "se_best_vis_100_200": sm["bands"]["100-200 keV"]["best_visible_phase"]["se_rms1"],
            }
        amp_sweep.append(row)
        r6q10 = row["res625_ell3_hot11_Q10"]["at_hard_peak"]["100-200 keV"]["rms1"]
        r6q3 = row["res625_ell3_hot11_Q3"]["at_hard_peak"]["100-200 keV"]["rms1"]
        r6m1 = row["res625_ell3_hot11_Q10_M1"]["at_hard_peak"]["100-200 keV"]["rms1"]
        r18q10 = row["res1840_ell2_mid7p5_Q10"]["at_hard_peak"]["100-200 keV"]["rms1"]
        r18q3 = row["res1840_ell2_mid7p5_Q3"]["at_hard_peak"]["100-200 keV"]["rms1"]
        rst = row["static_ell2_hot11"]["at_hard_peak"]["100-200 keV"]["rms1"]
        print(f"  xi/R={xi_r:.1e} ({row['xi_meters']:5.1f}m) @phi=0.542 (100-200): static={100*rst:4.2f}% | 625(Q3/Q10/M1)={100*r6q3:4.2f}/{100*r6q10:5.2f}/{100*r6m1:5.2f}% | 1840(Q3/Q10)={100*r18q3:4.2f}/{100*r18q10:5.2f}%")

    # 7. Optical-Depth / Pair-Multiplicity Window Sweep (M_pm in {0.5, 1.0, 2.0, 3.5, 6.0})
    print("\n--- Part B Optical-Depth / Pair-Multiplicity Window Sweep (xi/R=6e-3 & 2e-3) ---")
    mp_sweep = {}
    for xi_tag, xi_v in [("xi6e-3", 6e-3), ("xi2e-3", 2e-3)]:
        rows_mp = []
        bvp625_mp = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=xi_v, driver="ell3")
        for mp_v in [0.5, 1.0, 2.0, 3.5, 6.0]:
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                800000, 11.0, 2.0e15, 625.0,
                bvp625_mp["R_max_grid"], bvp625_mp["u_grid"], bvp625_mp["dI_dpsi"].real.copy(), bvp625_mp["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=mp_v,
                bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
                fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
                enable_light_travel=True, n_qpo_phase=16, n_rot_phase=12,
                inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=505
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            r_mp = {
                "mult_pair": mp_v,
                "mean_tau_2_45": sm["mean_tau_bundle"]["2-45 keV"],
                "mean_tau_25_100": sm["mean_tau_bundle"]["25-100 keV"],
                "mean_tau_100_200": sm["mean_tau_bundle"]["100-200 keV"],
                "at_hard_peak_2_45": sm["bands"]["2-45 keV"]["at_hard_peak"]["rms1"],
                "at_hard_peak_25_100": sm["bands"]["25-100 keV"]["at_hard_peak"]["rms1"],
                "at_hard_peak_100_200": sm["bands"]["100-200 keV"]["at_hard_peak"]["rms1"],
                "se_hard_peak_100_200": sm["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"],
            }
            rows_mp.append(r_mp)
            print(f"  [{xi_tag}] M_pm={mp_v:3.1f}: tau(25-100/100-200)={r_mp['mean_tau_25_100']:.2f}/{r_mp['mean_tau_100_200']:.2f} | @phi=0.542 100-200={100*r_mp['at_hard_peak_100_200']:.2f}+/-{100*r_mp['se_hard_peak_100_200']:.2f}%")
        mp_sweep[xi_tag] = rows_mp

    # 8. End-to-End Part A Eigenfunction -> Part B Alfvén BVP -> 3D RCS Coupling + Self-Consistent Poynting Lifetimes
    #    First: high-statistics (N_ph = 1.6e6) benchmark set (longest-lived modes per parity + key high-latitude modes)
    print("\n--- Part B End-to-End Part A Eigenfunction Coupling & Self-Consistent Poynting Lifetimes (E_mode = 1.0e44 erg, N_ph = 1.6e6) ---")
    mu_fid = 1.64e30
    bg_1p0 = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=1.00, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=48, eps_Xc=0.10)
    bg_0p87 = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=0.87, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=48, eps_Xc=0.10)
    eigen_coupled = []
    th_fp25 = np.arcsin(np.sqrt(1.0 / 5.76))
    for tag, bg_u, B_v, topo, fc_v, tgt_f, sgn, kT_u in [
        ("625 Dip 1.5e15 f=1 ev",    bg_1p0,  1.5e15, "dipole",        1.00,  625.0, +1, 11.0),
        ("625 Dip 2.0e15 f=1 od",    bg_1p0,  2.0e15, "dipole",        1.00,  625.0, -1, 11.0),
        ("625 Dip 2.0e15 f=1 ev",    bg_1p0,  2.0e15, "dipole",        1.00,  625.0, +1, 11.0),
        ("625 Eq dr=.87 2e15 f=1",   bg_0p87, 2.0e15, "dipole",        1.00,  625.0, +1, 11.0),
        ("625 Exp 1.5e15 f=.03 ev",  bg_1p0,  1.5e15, "expelled_core", 0.03,  625.0, +1, 11.0),
        ("625 Exp 1.5e15 f=.03 od",  bg_1p0,  1.5e15, "expelled_core", 0.03,  625.0, -1, 11.0),
        ("625 Exp 2.0e15 f=.02 od",  bg_1p0,  2.0e15, "expelled_core", 0.02,  625.0, -1, 11.0),
        ("625 Exp 2.0e15 f=.02 ev",  bg_1p0,  2.0e15, "expelled_core", 0.02,  625.0, +1, 11.0),
        ("1840 Dip 2.0e15 f=1 od",   bg_1p0,  2.0e15, "dipole",        1.00, 1840.0, -1,  7.5),
        ("1840 Exp 2.0e15 f=.02 od", bg_1p0,  2.0e15, "expelled_core", 0.02, 1840.0, -1,  7.5),
    ]:
        ep = extract_eigenmode_surface_profile(bg_u, n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v,
                                               target_freq=tgt_f, parity_sgn=sgn, E_target_erg=1.0e44)
        xi_25 = float(np.interp(th_fp25, ep["th"], np.sin(ep["th"]) * np.abs(ep["Y_surf"])))
        q_runs = {}
        for q_e in [3.0, 10.0]:
            bvp_e = solve_dipole_alfven_bvp_from_profile(ep["f_Hz"], ep["th"], ep["Y_surf"], B_pole=B_v, Q_ext=q_e)
            ex_e = compute_exterior_wave_energetics(bvp_e, B_pole=B_v, bundle_halfwidth_rad=1.0)
            tau_ext_full = float(2.0 * ep["E_mode_erg"] / max(ex_e["P_poynt_axisym_erg_s"], 1e-30))
            tau_ext_bndl = float(2.0 * ep["E_mode_erg"] / max(ex_e["P_poynt_bundle_erg_s"], 1e-30))
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                1600000, kT_u, B_v, ep["f_Hz"],
                bvp_e["R_max_grid"], bvp_e["u_grid"], bvp_e["dI_dpsi"].real.copy(), bvp_e["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0,
                bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
                fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
                enable_light_travel=True, n_qpo_phase=16, n_rot_phase=12,
                inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=303
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            q_runs[f"Q{int(q_e)}"] = {
                "max_dB_over_B0": float(np.max(bvp_e["dBphi_max_over_B0"])),
                "E_ext_axisym_erg": ex_e["E_ext_axisym_erg"],
                "P_poynt_axisym_erg_s": ex_e["P_poynt_axisym_erg_s"],
                "P_poynt_bundle_erg_s": ex_e["P_poynt_bundle_erg_s"],
                "P_balance_rel_diff": ex_e["P_balance_rel_diff"],
                "tau_ext_full_s": tau_ext_full,
                "tau_ext_bundle_s": tau_ext_bndl,
                "at_hard_peak": {
                    b: {
                        "rms1": sm["bands"][b]["at_hard_peak"]["rms1"],
                        "se_rms1": sm["bands"][b]["at_hard_peak"]["se_rms1"],
                        "rel_flux": sm["bands"][b]["at_hard_peak"]["rel_flux"],
                    } for b in ("2-45 keV", "25-100 keV", "100-200 keV")
                },
                "best_vis_2_45": sm["bands"]["2-45 keV"]["best_visible_phase"]["rms1"],
            }
        ec_row = {
            "label": tag, "B_pole_G": B_v, "topology": topo, "f_core": fc_v, "target_Hz": tgt_f, "parity_sgn": sgn,
            "kT_keV": kT_u, "f_Hz": ep["f_Hz"], "tau_damp_s": ep["tau_damp_s"], "E_mode_erg": ep["E_mode_erg"],
            "P_core_erg_s": ep["P_core_erg_s"], "xi_peak_over_R": ep["xi_peak_over_R"],
            "xi_19deg_over_R": ep["xi_19deg_over_R"], "xi_25deg_over_R": xi_25,
            "max_tensor_strain": ep["max_tensor_strain"], "results": q_runs,
        }
        eigen_coupled.append(ec_row)
        r3 = q_runs["Q3"]["at_hard_peak"]["100-200 keV"]["rms1"]
        r10 = q_runs["Q10"]["at_hard_peak"]["100-200 keV"]["rms1"]
        se10 = q_runs["Q10"]["at_hard_peak"]["100-200 keV"]["se_rms1"]
        te3 = q_runs["Q3"]["tau_ext_full_s"]
        te10 = q_runs["Q10"]["tau_ext_full_s"]
        print(f"  [{tag:24s}] f={ep['f_Hz']:6.1f}Hz tau={ep['tau_damp_s']:.4f}s xi19={ep['xi_19deg_over_R']:.2e} | tau_ext(Q3/10)={te3:.2f}/{te10:.2f}s | 100-200: Q3={100*r3:4.2f}%, Q10={100*r10:5.2f}+/-{100*se10:.2f}%")

    # 8b. Complete Full-Window Audit of ALL Part A Eigenmodes in 625 +/- 35 Hz and 1840 +/- 35 Hz
    #     (Addresses Review Points 1 & 2 completely: checks every mode in every window for footpoint amplitude,
    #      self-consistent Poynting lifetime tau_ext = 2E/P_poynt, and 3D RCS modulation at E_mode = 1e44 erg)
    print("\n--- Part B Complete Full-Window Eigenmode Audit (ALL modes in +/-35 Hz, E_mode = 1.0e44 erg, N_ph = 8e5) ---")
    full_window_audit = {}
    window_specs = [
        ("625_dip_2p0e15_f1",       bg_1p0,  2.0e15, "dipole",        1.00,  625.0, 11.0),
        ("1840_dip_2p0e15_f1",      bg_1p0,  2.0e15, "dipole",        1.00, 1840.0,  7.5),
        ("625_eq_dr0p87_2p0e15_f1", bg_0p87, 2.0e15, "dipole",        1.00,  625.0, 11.0),
        ("625_dip_1p5e15_f1",       bg_1p0,  1.5e15, "dipole",        1.00,  625.0, 11.0),
        ("625_exp_2p0e15_f0p02",    bg_1p0,  2.0e15, "expelled_core", 0.02,  625.0, 11.0),
        ("625_exp_1p5e15_f0p03",    bg_1p0,  1.5e15, "expelled_core", 0.03,  625.0, 11.0),
        ("1840_exp_2p0e15_f0p02",   bg_1p0,  2.0e15, "expelled_core", 0.02, 1840.0,  7.5),
        ("1840_exp_1p5e15_f0p03",   bg_1p0,  1.5e15, "expelled_core", 0.03, 1840.0,  7.5),
    ]
    for wkey, bg_u, B_v, topo, fc_v, tgt_f, kT_u in window_specs:
        all_m = extract_all_window_eigenmodes(bg_u, n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v,
                                              target_freq=tgt_f, window_hz=35.0, k_eigs=64, E_target_erg=1.0e44)
        print(f"  == Window [{wkey}] ({len(all_m)} modes in {tgt_f:.0f} +/- 35 Hz) ==")
        w_rows = []
        for m in all_m:
            q_data = {}
            for q_e in [3.0, 10.0]:
                bvp_m = solve_dipole_alfven_bvp_from_profile(m["f_Hz"], m["th"], m["Y_surf"], B_pole=B_v, Q_ext=q_e)
                ex_m = compute_exterior_wave_energetics(bvp_m, B_pole=B_v, bundle_halfwidth_rad=1.0)
                tau_ef = float(2.0 * m["E_mode_erg"] / max(ex_m["P_poynt_axisym_erg_s"], 1e-30))
                tau_eb = float(2.0 * m["E_mode_erg"] / max(ex_m["P_poynt_bundle_erg_s"], 1e-30))
                sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                    800000, kT_u, B_v, m["f_Hz"],
                    bvp_m["R_max_grid"], bvp_m["u_grid"], bvp_m["dI_dpsi"].real.copy(), bvp_m["dI_dpsi"].imag.copy(),
                    twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0, seed=303
                )
                sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
                q_data[f"Q{int(q_e)}"] = {
                    "max_dB_over_B0": float(np.max(bvp_m["dBphi_max_over_B0"])),
                    "E_ext_axisym_erg": ex_m["E_ext_axisym_erg"],
                    "P_poynt_axisym_erg_s": ex_m["P_poynt_axisym_erg_s"],
                    "P_poynt_bundle_erg_s": ex_m["P_poynt_bundle_erg_s"],
                    "P_balance_rel_diff": ex_m["P_balance_rel_diff"],
                    "tau_ext_full_s": tau_ef,
                    "tau_ext_bundle_s": tau_eb,
                    "hp_100_200_rms1": sm["bands"]["100-200 keV"]["at_hard_peak"]["rms1"],
                    "hp_100_200_se": sm["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"],
                    "hp_25_100_rms1": sm["bands"]["25-100 keV"]["at_hard_peak"]["rms1"],
                    "bv_2_45_rms1": sm["bands"]["2-45 keV"]["best_visible_phase"]["rms1"],
                }
            row_m = {
                "f_Hz": m["f_Hz"], "tau_damp_s": m["tau_damp_s"], "Q": m["Q"],
                "n_rad": m["n_rad"], "n_ang_nodes": m["n_ang_nodes"], "parity": m["parity"],
                "eq_sym": m["eq_sym"], "s_ratio": m["s_ratio"], "mean_cos2_theta": m["mean_cos2_theta"],
                "E_mode_erg": m["E_mode_erg"], "P_core_erg_s": m["P_core_erg_s"],
                "xi_peak_over_R": m["xi_peak_over_R"], "xi_19deg_over_R": m["xi_19deg_over_R"],
                "xi_25deg_over_R": m["xi_25deg_over_R"], "max_tensor_strain": m["max_tensor_strain"],
                "results": q_data,
            }
            w_rows.append(row_m)
            q3 = q_data["Q3"]; q10 = q_data["Q10"]
            print(f"    f={m['f_Hz']:7.2f}Hz tau={m['tau_damp_s']:.4f}s {m['parity']:4s} nr={m['n_rad']} na={m['n_ang_nodes']:2d} xi19={m['xi_19deg_over_R']:.2e} xi25={m['xi_25deg_over_R']:.2e} | tau_ext(3/10)={q3['tau_ext_full_s']:.3g}/{q10['tau_ext_full_s']:.3g}s | 100-200(Q3/10)={100*q3['hp_100_200_rms1']:4.2f}/{100*q10['hp_100_200_rms1']:4.2f}%")
        full_window_audit[wkey] = {
            "B_pole_G": B_v, "topology": topo, "f_core": fc_v, "target_Hz": tgt_f, "kT_keV": kT_u,
            "window_hz": 35.0, "n_modes": len(w_rows), "modes": w_rows,
        }

    # 8c. High-statistics (N_ph = 1.6e6) follow-up for representative high-latitude core-threading modes
    #     (656.9 Hz n=1, 622.9 Hz n=0, 1816.5 / 1831.1 / 1849.7 Hz n=3) & BVP grid convergence check on tau_ext
    print("\n--- Part B High-Stats Core-Threading High-Latitude Modes (N_ph = 1.6e6) & Eigenmode Poynting BVP Convergence ---")
    dip2_625_modes = extract_all_window_eigenmodes(bg_1p0, n_theta=48, B_pole=2.0e15, topology="dipole", f_core=1.0, target_freq=625.0)
    dip2_1840_modes = extract_all_window_eigenmodes(bg_1p0, n_theta=48, B_pole=2.0e15, topology="dipole", f_core=1.0, target_freq=1840.0)
    featured_hilat = []
    for tag, mlist, f_pick, par_pick, kT_u in [
        ("625 Dip 2.0e15 f=1 622.9 n=0",  dip2_625_modes,  622.90, "even", 11.0),
        ("625 Dip 2.0e15 f=1 650.4 n=1",  dip2_625_modes,  650.40, "odd",  11.0),
        ("625 Dip 2.0e15 f=1 656.9 n=1",  dip2_625_modes,  656.94, "even", 11.0),
        ("1840 Dip 2.0e15 f=1 1816.5 ev", dip2_1840_modes, 1816.51, "even", 7.5),
        ("1840 Dip 2.0e15 f=1 1831.1 ev", dip2_1840_modes, 1831.07, "even", 7.5),
        ("1840 Dip 2.0e15 f=1 1849.7 ev", dip2_1840_modes, 1849.71, "even", 7.5),
        ("1840 Dip 2.0e15 f=1 1849.7 od", dip2_1840_modes, 1849.71, "odd",  7.5),
    ]:
        m = min([x for x in mlist if x["parity"] == par_pick], key=lambda x: abs(x["f_Hz"] - f_pick))
        q_runs = {}
        for q_e in [3.0, 10.0]:
            bvp_m = solve_dipole_alfven_bvp_from_profile(m["f_Hz"], m["th"], m["Y_surf"], B_pole=2.0e15, Q_ext=q_e)
            ex_m = compute_exterior_wave_energetics(bvp_m, B_pole=2.0e15, bundle_halfwidth_rad=1.0)
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                1600000, kT_u, 2.0e15, m["f_Hz"],
                bvp_m["R_max_grid"], bvp_m["u_grid"], bvp_m["dI_dpsi"].real.copy(), bvp_m["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0, seed=303
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee, include_full_profiles=False)
            q_runs[f"Q{int(q_e)}"] = {
                "max_dB_over_B0": float(np.max(bvp_m["dBphi_max_over_B0"])),
                "E_ext_axisym_erg": ex_m["E_ext_axisym_erg"],
                "P_poynt_axisym_erg_s": ex_m["P_poynt_axisym_erg_s"],
                "P_poynt_bundle_erg_s": ex_m["P_poynt_bundle_erg_s"],
                "P_balance_rel_diff": ex_m["P_balance_rel_diff"],
                "tau_ext_full_s": float(2.0 * m["E_mode_erg"] / max(ex_m["P_poynt_axisym_erg_s"], 1e-30)),
                "tau_ext_bundle_s": float(2.0 * m["E_mode_erg"] / max(ex_m["P_poynt_bundle_erg_s"], 1e-30)),
                "at_hard_peak": {
                    b: {
                        "rms1": sm["bands"][b]["at_hard_peak"]["rms1"],
                        "se_rms1": sm["bands"][b]["at_hard_peak"]["se_rms1"],
                        "rel_flux": sm["bands"][b]["at_hard_peak"]["rel_flux"],
                    } for b in ("2-45 keV", "25-100 keV", "100-200 keV")
                },
                "best_vis_2_45": sm["bands"]["2-45 keV"]["best_visible_phase"]["rms1"],
            }
        row_h = {
            "label": tag, "B_pole_G": 2.0e15, "topology": "dipole", "f_core": 1.0,
            "target_Hz": 625.0 if f_pick < 1000.0 else 1840.0, "parity": m["parity"], "n_rad": m["n_rad"],
            "n_ang_nodes": m["n_ang_nodes"], "kT_keV": kT_u, "f_Hz": m["f_Hz"], "tau_damp_s": m["tau_damp_s"],
            "E_mode_erg": m["E_mode_erg"], "P_core_erg_s": m["P_core_erg_s"],
            "xi_peak_over_R": m["xi_peak_over_R"], "xi_19deg_over_R": m["xi_19deg_over_R"],
            "xi_25deg_over_R": m["xi_25deg_over_R"], "max_tensor_strain": m["max_tensor_strain"],
            "results": q_runs,
        }
        featured_hilat.append(row_h)
        r3 = q_runs["Q3"]["at_hard_peak"]["100-200 keV"]; r10 = q_runs["Q10"]["at_hard_peak"]["100-200 keV"]
        print(f"  [{tag:28s}] f={m['f_Hz']:7.2f}Hz tau={m['tau_damp_s']:.4f}s xi19={m['xi_19deg_over_R']:.2e} xi25={m['xi_25deg_over_R']:.2e} | 100-200: Q3={100*r3['rms1']:4.2f}+/-{100*r3['se_rms1']:.2f}%, Q10={100*r10['rms1']:4.2f}+/-{100*r10['se_rms1']:.2f}%")

    eigen_poynt_conv = []
    for clab, B_v, fc_v, tf, sgn in [
        ("625 Exp 2.0e15 f=.02 od",  2.0e15, 0.02,  625.0, -1),
        ("625 Exp 2.0e15 f=.02 ev",  2.0e15, 0.02,  625.0, +1),
        ("625 Exp 1.5e15 f=.03 ev",  1.5e15, 0.03,  625.0, +1),
        ("625 Exp 1.5e15 f=.03 od",  1.5e15, 0.03,  625.0, -1),
        ("1840 Exp 2.0e15 f=.02 od", 2.0e15, 0.02, 1840.0, -1),
    ]:
        ep_c = extract_eigenmode_surface_profile(bg_1p0, n_theta=48, B_pole=B_v, topology="expelled_core", f_core=fc_v,
                                                 target_freq=tf, parity_sgn=sgn, E_target_erg=1.0e44)
        cr = {"label": clab, "f_Hz": ep_c["f_Hz"], "B_pole_G": B_v}
        for dtag, rmin, rmax, nsh, ns in [
            ("g128x120",        1.4,  28.0, 128, 120),
            ("g256x240",        1.4,  28.0, 256, 240),
            ("dom_1p05_60",     1.05, 60.0, 240, 200),
            ("dom_1p05_100",    1.05,100.0, 280, 240),
        ]:
            rg = np.geomspace(rmin, rmax, nsh)
            b3 = solve_dipole_alfven_bvp_from_profile(ep_c["f_Hz"], ep_c["th"], ep_c["Y_surf"], B_pole=B_v, R_max_grid=rg, n_s=ns, Q_ext=3.0)
            e3 = compute_exterior_wave_energetics(b3, B_pole=B_v, bundle_halfwidth_rad=1.0)
            b10 = solve_dipole_alfven_bvp_from_profile(ep_c["f_Hz"], ep_c["th"], ep_c["Y_surf"], B_pole=B_v, R_max_grid=rg, n_s=ns, Q_ext=10.0)
            e10 = compute_exterior_wave_energetics(b10, B_pole=B_v, bundle_halfwidth_rad=1.0)
            cr[dtag] = {
                "tau_ext_Q3_s": float(2.0e44 / e3["P_poynt_axisym_erg_s"]),
                "tau_ext_Q10_s": float(2.0e44 / e10["P_poynt_axisym_erg_s"]),
                "bal_Q3": e3["P_balance_rel_diff"],
                "bal_Q10": e10["P_balance_rel_diff"],
            }
        q_sw = {}
        for q_e in [1.0, 2.0, 3.0, 5.0, 10.0, 20.0]:
            bq = solve_dipole_alfven_bvp_from_profile(ep_c["f_Hz"], ep_c["th"], ep_c["Y_surf"], B_pole=B_v, Q_ext=q_e)
            eq = compute_exterior_wave_energetics(bq, B_pole=B_v, bundle_halfwidth_rad=1.0)
            q_sw[f"Q{int(q_e)}"] = float(2.0e44 / eq["P_poynt_axisym_erg_s"])
        cr["qext_sweep_tau_ext_s"] = q_sw
        eigen_poynt_conv.append(cr)
        print(f"  Poynt conv [{clab:24s}]: 128x120={cr['g128x120']['tau_ext_Q3_s']:.3f}/{cr['g128x120']['tau_ext_Q10_s']:.3f}s | 256x240={cr['g256x240']['tau_ext_Q3_s']:.3f}/{cr['g256x240']['tau_ext_Q10_s']:.3f}s | [1.05,100]={cr['dom_1p05_100']['tau_ext_Q3_s']:.3f}/{cr['dom_1p05_100']['tau_ext_Q10_s']:.3f}s")

    # 8d. Completeness (k_eigs=120 vs 64), 64x64 Part A mesh check for high-lat & expelled modes, & kT=7.5 PCA check
    print("\n--- Part B Completeness (k=120), 64x64 Mesh Convergence & kT=7.5 Off-Axis PCA Diagnostics ---")
    rev_checks = {"k120_completeness": [], "mesh64_eigen_check": [], "pca_kT7p5_check": []}
    for clab, B_v, topo, fc_v, tf in [
        ("625_dip_2p0e15_f1",     2.0e15, "dipole",        1.00,  625.0),
        ("1840_dip_2p0e15_f1",    2.0e15, "dipole",        1.00, 1840.0),
        ("625_exp_2p0e15_f0p02",  2.0e15, "expelled_core", 0.02,  625.0),
        ("1840_exp_2p0e15_f0p02", 2.0e15, "expelled_core", 0.02, 1840.0),
    ]:
        n64 = full_window_audit[clab]["n_modes"]
        m120 = extract_all_window_eigenmodes(bg_1p0, n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v,
                                             target_freq=tf, window_hz=35.0, k_eigs=120, E_target_erg=1.0e44)
        rev_checks["k120_completeness"].append({"window": clab, "n_k64": n64, "n_k120": len(m120), "exact_match": (n64 == len(m120))})
        print(f"  k=64 vs k=120 [{clab:22s}]: {n64} vs {len(m120)} (match={n64 == len(m120)})")

    bg_64 = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=1.00, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=64, eps_Xc=0.10)
    for clab, B_v, topo, fc_v, tf in [
        ("625_dip_2p0e15_f1",     2.0e15, "dipole",        1.00,  625.0),
        ("1840_dip_2p0e15_f1",    2.0e15, "dipole",        1.00, 1840.0),
        ("625_exp_2p0e15_f0p02",  2.0e15, "expelled_core", 0.02,  625.0),
        ("625_exp_1p5e15_f0p03",  1.5e15, "expelled_core", 0.03,  625.0),
        ("1840_exp_2p0e15_f0p02", 2.0e15, "expelled_core", 0.02, 1840.0),
    ]:
        m64 = extract_all_window_eigenmodes(bg_64, n_theta=64, B_pole=B_v, topology=topo, f_core=fc_v,
                                            target_freq=tf, window_hz=35.0, k_eigs=64, E_target_erg=1.0e44)
        rows64 = []
        for x in m64:
            if (topo == "dipole" and (x["xi_19deg_over_R"] > 3e-4 or x["tau_damp_s"] > 0.03)) or (topo == "expelled_core" and x["s_ratio"] > 0.8):
                b3 = solve_dipole_alfven_bvp_from_profile(x["f_Hz"], x["th"], x["Y_surf"], B_pole=B_v, Q_ext=3.0)
                e3 = compute_exterior_wave_energetics(b3, B_pole=B_v, bundle_halfwidth_rad=1.0)
                b10 = solve_dipole_alfven_bvp_from_profile(x["f_Hz"], x["th"], x["Y_surf"], B_pole=B_v, Q_ext=10.0)
                e10 = compute_exterior_wave_energetics(b10, B_pole=B_v, bundle_halfwidth_rad=1.0)
                rows64.append({
                    "f_Hz": x["f_Hz"], "tau_damp_s": x["tau_damp_s"], "parity": x["parity"], "n_rad": x["n_rad"],
                    "xi_19deg_over_R": x["xi_19deg_over_R"], "xi_25deg_over_R": x["xi_25deg_over_R"],
                    "tau_ext_Q3_s": float(2.0e44 / max(e3["P_poynt_axisym_erg_s"], 1e-30)),
                    "tau_ext_Q10_s": float(2.0e44 / max(e10["P_poynt_axisym_erg_s"], 1e-30)),
                })
        rev_checks["mesh64_eigen_check"].append({"window": clab, "n_total_64x64": len(m64), "modes": rows64})
        print(f"  64x64 [{clab:22s}]: {len(m64)} total modes ({len(rows64)} active/eq recorded)")

    for tag, f_hz, drv in [("625_ell3", 625.0, "ell3"), ("1840_ell2", 1840.0, "ell2")]:
        bvp_75 = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=2e-3, driver=drv)
        for tw in [0.15, 0.50]:
            sr, ee_p = run_time_retarded_rcs_mc_spec_rot(
                800000, 7.5, 2.0e15, f_hz,
                bvp_75["R_max_grid"], bvp_75["u_grid"], bvp_75["dI_dpsi"].real.copy(), bvp_75["dI_dpsi"].imag.copy(),
                twist_bg_rad=tw, beta_e=0.72, mult_pair=2.0, seed=303
            )
            Emid = np.sqrt(ee_p[:-1] * ee_p[1:])
            for sig_al in [1.0, 2.5]:
                w45, wall, Erec = build_pca_offaxis_weights(Emid, sigma_al=sig_al)
                c45 = np.einsum("e,berq->brq", w45, sr)
                frot = c45.sum(axis=(0, 2)); fmax = float(frot.max())
                r54 = rms_with_batch_se(c45[:, 6, :])
                bv = max([rms_with_batch_se(c45[:, ir, :]) for ir in range(12) if frot[ir] / fmax >= 0.25], key=lambda x: x["rms1"])
                rev_checks["pca_kT7p5_check"].append({
                    "mode": tag, "kT_keV": 7.5, "Q_ext": 10.0, "twist_bg_rad": tw, "sigma_Al_g_cm2": sig_al,
                    "hp_0542_rms1": r54["rms1"], "hp_0542_rel_flux": float(frot[6] / fmax),
                    "best_vis_rms1": bv["rms1"], "best_vis_se": bv["se_rms1"],
                })
                print(f"  PCA kT=7.5 {tag:9s} Q=10 tw={tw:.2f} Al={sig_al:.1f}: @0.542={100*r54['rms1']:5.2f}%(F={frot[6]/fmax:.2f}) | bv={100*bv['rms1']:4.2f}%")

    # 9. Physical Off-Axis RXTE PCA Response Convolution Test (N_ph = 1.6e6)
    print("\n--- Part B Physical Off-Axis RXTE PCA Response Convolution (N_ph = 1.6e6) ---")
    offaxis_pca = {}
    for tag, f_hz, drv, kT_p, xi_p, q_p in [
        ("625_ell3_kT11_xi6e-3_Q10",   625.0,  "ell3", 11.0, 6e-3, 10.0),
        ("625_ell3_kT4p5_xi6e-3_Q10",  625.0,  "ell3",  4.5, 6e-3, 10.0),
        ("625_ell3_kT4p5_xi6e-3_Q3",   625.0,  "ell3",  4.5, 6e-3,  3.0),
        ("625_ell3_kT4p5_xi2e-3_Q10",  625.0,  "ell3",  4.5, 2e-3, 10.0),
        ("1840_ell2_kT4p5_xi6e-3_Q10",1840.0,  "ell2",  4.5, 6e-3, 10.0),
        ("1840_ell2_kT4p5_xi2e-3_Q10",1840.0,  "ell2",  4.5, 2e-3, 10.0),
    ]:
        bvp_p = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=q_p, xi_surf_over_R=xi_p, driver=drv)
        sr, ee_p = run_time_retarded_rcs_mc_spec_rot(
            1600000, kT_p, 2.0e15, f_hz,
            bvp_p["R_max_grid"], bvp_p["u_grid"], bvp_p["dI_dpsi"].real.copy(), bvp_p["dI_dpsi"].imag.copy(),
            twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0, seed=303
        )
        Emid = np.sqrt(ee_p[:-1] * ee_p[1:])
        rows_pca = []
        for sig_al in [0.0, 1.0, 2.5, 5.0]:
            w45, wall, Erec = build_pca_offaxis_weights(Emid, sigma_al=sig_al)
            c45 = np.einsum("e,berq->brq", w45, sr)
            spec_all = sr.sum(axis=(0, 2, 3)) * wall
            E_pk = float(Erec[int(np.argmax(spec_all))])
            frac_hi = float(np.sum((sr.sum(axis=(0, 2, 3)) * w45)[Emid >= 45.0]) / max(np.sum(sr.sum(axis=(0, 2, 3)) * w45), 1e-30))
            frot = c45.sum(axis=(0, 2))
            fmax = float(frot.max()) if frot.max() > 0 else 1.0
            r54 = rms_with_batch_se(c45[:, 6, :]); r54["rel_flux"] = float(frot[6] / fmax); r54["rot_phase"] = 6.5 / 12.0
            r96 = rms_with_batch_se(c45[:, 11, :]); r96["rel_flux"] = float(frot[11] / fmax); r96["rot_phase"] = 11.5 / 12.0
            vis = []
            for ir in range(12):
                if frot[ir] / fmax >= 0.25:
                    rr = rms_with_batch_se(c45[:, ir, :])
                    rr["rot_phase"] = (ir + 0.5) / 12.0; rr["rel_flux"] = float(frot[ir] / fmax)
                    vis.append(rr)
            bv = max(vis, key=lambda x: x["rms1"])
            rows_pca.append({
                "sigma_Al_g_cm2": sig_al, "E_rec_peak_keV": E_pk, "frac_from_Einc_ge_45keV": frac_hi,
                "at_hard_peak_0p542": r54, "at_soft_peak_0p958": r96, "best_visible_lt45": bv,
            })
        offaxis_pca[tag] = rows_pca
        r1 = rows_pca[1]; r2 = rows_pca[2]
        print(f"  [{tag:27s}] Al=1.0(Epk={r1['E_rec_peak_keV']:4.1f}keV): @0.542={100*r1['at_hard_peak_0p542']['rms1']:4.2f}%(F={r1['at_hard_peak_0p542']['rel_flux']:.2f}), bv={100*r1['best_visible_lt45']['rms1']:4.2f}+/-{100*r1['best_visible_lt45']['se_rms1']:.2f}% | Al=2.5(Epk={r2['E_rec_peak_keV']:4.1f}keV): @0.542={100*r2['at_hard_peak_0p542']['rms1']:4.2f}%, bv={100*r2['best_visible_lt45']['rms1']:4.2f}%")

    # 10. Post-Flare Background Twist (Delta phi_bg) & Fixed Pair Speed (beta_e) Sensitivity at Viable xi/R_* = 2e-3
    twist_beta_sens = run_postflare_twist_beta_section(bg_1p0)

    # 10b. Joint twist x Q_ext check for 1840 Hz & off-axis RXTE PCA at viable xi/R_* = 2e-3 (+ Part A eigenmode)
    lowtwist_1840_pca = run_lowtwist_1840_pca_section(bg_1p0=bg_1p0)

    # 10c. Viewing-angle, bundle-width, and fireball-size geometry robustness check
    geom_rob = run_geometry_robustness_section()

    # 11. Independent Brute-Force Direct-Phase MC Verification (zero Radon-Nikodym)
    print("\n--- Part B Clean-Room Brute-Force Direct-Phase MC Cross-Check ---")
    bf_verify = []
    for xi_bf, q_bf, tw_bf, nph_bf, rn_ref_val, rn_ref_se in [
        (6e-3, 10.0, 0.50, 1600000,
         [r for r in qext_sweep["625_ell3_hot11_xi6e-3"] if r["Q_ext"] == 10.0][0]["bands"]["100-200 keV"]["at_hard_peak"]["rms1"],
         [r for r in qext_sweep["625_ell3_hot11_xi6e-3"] if r["Q_ext"] == 10.0][0]["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"]),
        (2e-3, 10.0, 0.50, 1600000,
         [r for r in qext_sweep["625_ell3_hot11_xi2e-3"] if r["Q_ext"] == 10.0][0]["bands"]["100-200 keV"]["at_hard_peak"]["rms1"],
         [r for r in qext_sweep["625_ell3_hot11_xi2e-3"] if r["Q_ext"] == 10.0][0]["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"]),
        (2e-3, 10.0, 0.15, 2400000,
         [r for r in twist_beta_sens["twist_Q10"] if abs(r["twist_bg_rad"] - 0.15) < 1e-6][0]["hp_100_200_rms1"],
         [r for r in twist_beta_sens["twist_Q10"] if abs(r["twist_bg_rad"] - 0.15) < 1e-6][0]["hp_100_200_se"]),
    ]:
        bvp_bf = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=q_bf, xi_surf_over_R=xi_bf, driver="ell3")
        br_bf = run_bruteforce_direct_mc(nph_bf, 11.0, 2.0e15, 625.0, bvp_bf["R_max_grid"], bvp_bf["u_grid"],
                                         bvp_bf["dI_dpsi"].real.copy(), bvp_bf["dI_dpsi"].imag.copy(),
                                         twist_bg_rad=tw_bf, seed=707)
        r100_bf = rms_with_batch_se(br_bf[:, 3, 6, :])
        bf_row = {
            "xi_over_R": xi_bf, "Q_ext": q_bf, "twist_bg_rad": tw_bf, "n_photons": nph_bf,
            "bruteforce_100_200_hp": r100_bf["rms1"], "bruteforce_se": r100_bf["se_rms1"],
            "rn_100_200_hp": rn_ref_val, "rn_se": rn_ref_se,
            "z_diff": abs(r100_bf["rms1"] - rn_ref_val) / np.sqrt(r100_bf["se_rms1"] ** 2 + rn_ref_se ** 2),
        }
        bf_verify.append(bf_row)
        print(f"  xi={xi_bf:.0e} Q={q_bf:.0f} tw={tw_bf:.2f}: Brute-Force={100*bf_row['bruteforce_100_200_hp']:.2f}+/-{100*bf_row['bruteforce_se']:.2f}% vs RN={100*bf_row['rn_100_200_hp']:.2f}+/-{100*bf_row['rn_se']:.2f}% (|z|={bf_row['z_diff']:.2f} sigma)")

    part_b = {
        "tlk02_analytic_test": tlk,
        "static_parity_test": {
            "ell2_max_dB_over_B0": float(bvp_static_l2["dBphi_max_over_B0"].max()),
            "ell3_max_dB_over_B0": float(bvp_static_l3["dBphi_max_over_B0"].max()),
        },
        "bvp_convergence": bvp_conv,
        "mc_convergence": mc_conv,
        "bvp_resonance_spectra": bvp_spectra,
        "exterior_wave_energetics": ext_energetics,
        "science_suite": sci_results,
        "qext_sweep": qext_sweep,
        "amplitude_scaling": amp_sweep,
        "optical_depth_window": mp_sweep,
        "eigenfunction_coupled_rcs": eigen_coupled,
        "eigenmode_full_window_audit": full_window_audit,
        "eigenmode_hilat_featured_rcs": featured_hilat,
        "eigenmode_poynting_bvp_conv": eigen_poynt_conv,
        "revision_robustness_checks": rev_checks,
        "offaxis_pca_response": offaxis_pca,
        "postflare_twist_beta_sensitivity": twist_beta_sens,
        "lowtwist_1840_and_pca": lowtwist_1840_pca,
        "geometry_robustness": geom_rob,
        "bruteforce_direct_mc_check": bf_verify,
    }
    json.dump(part_b, open(os.path.join(OUT_DIR, "partB_exterior.json"), "w"), indent=2)
    print(f"Part B finished in {time.time() - t0:.1f}s -> {os.path.join(OUT_DIR, 'partB_exterior.json')}")
    return part_b


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    t_start = time.time()
    pa = run_part_a()
    pb = run_part_b(pa)
    print(f"\nALL PC-002295 COMPUTATIONS COMPLETED in {time.time() - t_start:.1f}s!")
