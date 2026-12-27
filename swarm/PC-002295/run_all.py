"""Master reproducible analysis script for PC-002295:
Mode identification, core-crust continuum damping bounds, and exterior relativistic Alfvén-wave
loop-resonance + 3D time-retarded Monte-Carlo RCS X-ray modulation for 625 Hz & 1840 Hz magnetar QPOs.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-002295/run_all.py
"""

import json
import os
import time
import numpy as np

from interior_modes import (
    build_ns_background,
    solve_uncoupled_crust_modes,
    assemble_2d_fem,
    embed_crust_mode_in_full_star,
    solve_crust_dtn_complex_modes,
    exact_fieldline_core_dtn_resolvent,
    time_domain_ringdown,
    wkb_impedance_damping,
)
from exterior_rcs import (
    solve_dipole_alfven_bvp,
    run_time_retarded_rcs_mc_rn,
    rms_with_batch_se,
    verify_tlk02_static_limit,
)

OUT_DIR = "submission/PC-002295"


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
    # Prefer longest-lived among modes within 25 Hz of f_target, else closest in frequency
    near = [m for m in cand if abs(m["f_Hz"] - f_target) <= 35.0]
    if near:
        return max(near, key=lambda m: m["tau_damp_s"])
    return min(cand, key=lambda m: abs(m["f_Hz"] - f_target))


def run_part_a():
    t0 = time.time()
    print("================ PART A: INTERIOR CRUST-CORE MODE IDENTIFICATION & DAMPING ================")
    # Calibrate fiducial DH/SLy4 TOV star so B=0 n=1 ~ 625 Hz and n=3 ~ 1830-1850 Hz (ratio ~ 2.91-2.94!)
    # Earlier mu_cc=1.55e30, dr=1.00 km gave n=1=609.3, n=3=1769.7 (ratio 2.905); scaling mu_cc to 1.63e30 puts n=1=624.8, n=3=1815 Hz!
    mu_fid = 1.64e30
    dr_fid = 1.00

    # 1. Limiting-case tests (B=0 crustal spectrum + CN energy conservation)
    bg0 = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=50, n_crust=48, eps_Xc=0.10)
    f_low, hi_b0, fem_cr0 = solve_uncoupled_crust_modes(bg0, n_theta=48, n_modes=10)
    n1_b0 = min([m for m in hi_b0 if 580 < m["freq_Hz"] < 680 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    n2_b0 = min([m for m in hi_b0 if 1150 < m["freq_Hz"] < 1450 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    n3_b0 = min([m for m in hi_b0 if 1700 < m["freq_Hz"] < 2100 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    print(f"B=0 TOV Crust (M=1.4 Msun, R=11.7 km, dr={dr_fid} km, mu_cc={mu_fid:.2e}):")
    print(f"  n=0 [Hz]: {np.round(f_low[:8], 2)}")
    print(f"  n=1={n1_b0['freq_Hz']:.2f} Hz, n=2={n2_b0['freq_Hz']:.2f} Hz (f2/f1={n2_b0['freq_Hz']/n1_b0['freq_Hz']:.3f}), n=3={n3_b0['freq_Hz']:.2f} Hz (f3/f1={n3_b0['freq_Hz']/n1_b0['freq_Hz']:.3f})")

    # Energy-conserving Crank-Nicolson test (gamma_core=0 -> E_drift < 1e-13!)
    bg_cn = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=40, n_crust=24, eps_Xc=0.10)
    _, hi_cn, _ = solve_uncoupled_crust_modes(bg_cn, n_theta=20, n_modes=6)
    n1_cn = min([m for m in hi_cn if 580 < m["freq_Hz"] < 680 and m["eq_sym"] < -0.5], key=lambda x: x["freq_Hz"])
    fem_full = assemble_2d_fem(bg_cn, n_theta=20, B_pole=1.0e15, topology="dipole", f_core=1.0, crust_only=False)
    u1_full = embed_crust_mode_in_full_star(n1_cn["u2d"], fem_full["nr"], bg_cn["i_cc"])
    td_chk = time_domain_ringdown(fem_full, u1_full, dt=5e-5, t_end=0.04, gamma_core=0.0)
    print(f"  Symplectic CN energy drift (B=1e15 G, gamma=0): {td_chk['energy_drift_rel']:.2e}")

    # 2. Convergence Table (+1 size beyond relied 48x48: test 20x20, 32x32, 48x48, 64x64!)
    print("\n--- Part A Mesh Convergence (B=1.0e15 G, eps_Xc=0.10, dipole f_core=1.0 & expelled f_core=0.12) ---")
    conv_mesh = []
    for n_cr, n_th in [(20, 20), (32, 32), (48, 48), (64, 64)]:
        tc = time.time()
        bg_c = build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=n_cr, eps_Xc=0.10)
        res_d, fem_d = solve_crust_dtn_complex_modes(bg_c, n_theta=n_th, B_pole=1.0e15, topology="dipole", f_core=1.0, target_freqs=(625.0, 1840.0))
        res_e, fem_e = solve_crust_dtn_complex_modes(bg_c, n_theta=n_th, B_pole=1.0e15, topology="expelled_core", f_core=0.12, target_freqs=(625.0, 1840.0))
        m1_d = pick_best_mode(res_d[0], 625.0, prefer_sym=-1)
        m3_d = pick_best_mode(res_d[1], 1840.0, prefer_sym=-1)
        m1_e = pick_best_mode(res_e[0], 625.0, prefer_sym=-1)
        m3_e = pick_best_mode(res_e[1], 1840.0, prefer_sym=-1)
        row = {
            "grid": f"{n_cr}x{n_th}",
            "dip_f1_Hz": m1_d["f_Hz"], "dip_tau1_s": m1_d["tau_damp_s"],
            "dip_f3_Hz": m3_d["f_Hz"], "dip_tau3_s": m3_d["tau_damp_s"],
            "exp_f1_Hz": m1_e["f_Hz"], "exp_tau1_s": m1_e["tau_damp_s"],
            "exp_f3_Hz": m3_e["f_Hz"], "exp_tau3_s": m3_e["tau_damp_s"],
            "time_s": round(time.time() - tc, 2),
        }
        conv_mesh.append(row)
        print(f"  {row['grid']:5s}: dip n1=({row['dip_f1_Hz']:6.2f} Hz, tau={row['dip_tau1_s']:.4f}s), n3=({row['dip_f3_Hz']:7.2f} Hz, tau={row['dip_tau3_s']:.4f}s) | exp0.12 n1=({row['exp_f1_Hz']:6.2f} Hz, tau={row['exp_tau1_s']:.4f}s), n3=({row['exp_f3_Hz']:7.2f} Hz, tau={row['exp_tau3_s']:.4f}s) ({row['time_s']}s)")

    # 3. Cross-Method Verification: Rad-DtN vs Exact 1D-Field-Line Core DtN (n_s_core=300,500,800) vs WKB!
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

    # 4. Full Physics Survey: 4 Magnetic Topologies + 2D Phase Diagram in (B_pole, f_core, eps_Xc) at 48x48!
    print("\n--- Part A Phase Diagram: (B_pole, f_core, eps_Xc) & 4 Magnetic Topologies (48x48) ---")
    phase_grid = []
    B_list = [3.0e14, 5.0e14, 1.0e15, 1.5e15, 2.0e15, 3.0e15]
    fc_list = [1.0, 0.50, 0.25, 0.12, 0.06, 0.03]
    exc_list = [0.04, 0.10, 0.30, 1.00]
    # Run (B, f_core) grid at fiducial eps_Xc=0.10, plus (B, eps_Xc) grid at f_core=1.0 and f_core=0.12!
    bg_48_by_exc = {
        exc: build_ns_background(M_solar=1.4, R_km=11.7, dr_crust_km=dr_fid, rho_cc=1.30e14, mu_cc=mu_fid, n_core=30, n_crust=48, eps_Xc=exc)
        for exc in exc_list
    }
    # 4a: (B_pole x f_core) at eps_Xc = 0.10
    bf_grid = []
    for B_v in B_list:
        for fc_v in fc_list:
            topo = "dipole" if fc_v == 1.0 else "expelled_core"
            res_m, fem_m = solve_crust_dtn_complex_modes(bg_48_by_exc[0.10], n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v, target_freqs=(625.0, 1840.0))
            m1_odd = pick_best_mode(res_m[0], 625.0, prefer_sym=-1)
            m1_evn = pick_best_mode(res_m[0], 625.0, prefer_sym=+1)
            m3_odd = pick_best_mode(res_m[1], 1840.0, prefer_sym=-1)
            wkb1 = wkb_impedance_damping(bg_48_by_exc[0.10], fem_m["Br"][0], fem_m["th"], m1_odd["f_Hz"], np.array(m1_odd["surf_profile"]))
            bf_grid.append({
                "B_pole_G": B_v, "f_core": fc_v, "eps_Xc": 0.10,
                "f1_odd_Hz": m1_odd["f_Hz"], "tau1_odd_s": m1_odd["tau_damp_s"], "Q1_odd": m1_odd["Q"],
                "f1_even_Hz": m1_evn["f_Hz"], "tau1_even_s": m1_evn["tau_damp_s"], "Q1_even": m1_evn["Q"],
                "f3_odd_Hz": m3_odd["f_Hz"], "tau3_odd_s": m3_odd["tau_damp_s"], "Q3_odd": m3_odd["Q"],
                "wkb_tau1_s": wkb1["tau_damp_s"],
            })
        s_row = [r["tau1_odd_s"] for r in bf_grid[-len(fc_list):]]
        print(f"  B={B_v:.1e} G (eps_Xc=0.10) tau1_odd across f_core={fc_list}: {[round(x, 3) for x in s_row]} s")

    # 4b: (B_pole x eps_Xc) at f_core = 1.0 (core-threading) and f_core = 0.10 (expelled)
    bexc_grid = []
    for exc in exc_list:
        for B_v in [5e14, 1e15, 1.5e15, 2e15]:
            for fc_v in [1.0, 0.10]:
                topo = "dipole" if fc_v == 1.0 else "expelled_core"
                res_m, _ = solve_crust_dtn_complex_modes(bg_48_by_exc[exc], n_theta=48, B_pole=B_v, topology=topo, f_core=fc_v, target_freqs=(625.0, 1840.0))
                m1 = pick_best_mode(res_m[0], 625.0, prefer_sym=-1)
                m3 = pick_best_mode(res_m[1], 1840.0, prefer_sym=-1)
                # Gabler+18 Eq. (1) breakout threshold (B_14 = 17.23 * sqrt(eps_Xc * mu_cc / 2.09e30))
                B_break_G = 17.23e14 * np.sqrt(exc * mu_fid / 2.09e30)
                bexc_grid.append({
                    "eps_Xc": exc, "B_pole_G": B_v, "f_core": fc_v,
                    "B_break_Gabler18_G": float(B_break_G),
                    "f1_Hz": m1["f_Hz"], "tau1_s": m1["tau_damp_s"], "Q1": m1["Q"],
                    "f3_Hz": m3["f_Hz"], "tau3_s": m3["tau_damp_s"], "Q3": m3["Q"],
                })

    # 4c: 4 Magnetic Topologies comparison at SGR 1806-20 fiducial B_pole = 1.5e15 G, eps_Xc = 0.10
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
        m3 = pick_best_mode(res_t[1], 1840.0)
        row = {
            "label": label, "topology": topo, "f_core": fc_v, "q_quad": qq, "B_tor_ratio": btor,
            "f1_Hz": m1["f_Hz"], "tau1_s": m1["tau_damp_s"], "Q1": m1["Q"],
            "f3_Hz": m3["f_Hz"], "tau3_s": m3["tau_damp_s"], "Q3": m3["Q"],
            "f3_over_f1": m3["f_Hz"] / m1["f_Hz"],
            "tau3_over_tau1": m3["tau_damp_s"] / m1["tau_damp_s"],
        }
        topo_comp.append(row)
        print(f"  Topo [{label:34s}]: n1=({row['f1_Hz']:6.1f} Hz, tau={row['tau1_s']:.4f}s, Q={row['Q1']:6.1f}) | n3=({row['f3_Hz']:6.1f} Hz, tau={row['tau3_s']:.4f}s, Q={row['Q3']:6.1f}, f3/f1={row['f3_over_f1']:.3f})")

    # 4d: Equatorial Waveguide Localization vs B_pole (van Hoven & Levin 2012 turnover at B >= 2e15 G!)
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

    part_a = {
        "fiducial_star": {"M_solar": 1.4, "R_km": 11.7, "dr_crust_km": dr_fid, "mu_cc_erg_cm3": mu_fid, "rho_cc_g_cm3": 1.30e14, "compactness": float(bg0["compactness"]), "ePhi_surf": float(bg0["eP"][-1])},
        "limiting_B0_modes": {"n0_Hz": [float(x) for x in f_low[:8]], "n1_Hz": n1_b0["freq_Hz"], "n2_Hz": n2_b0["freq_Hz"], "n3_Hz": n3_b0["freq_Hz"], "f3_over_f1": n3_b0["freq_Hz"] / n1_b0["freq_Hz"]},
        "cn_energy_drift_rel": td_chk["energy_drift_rel"],
        "mesh_convergence": conv_mesh,
        "three_way_cross_validation": cross_val,
        "B_fcore_grid_eps010": bf_grid,
        "B_epsXc_grid": bexc_grid,
        "topology_comparison_1p5e15G": topo_comp,
        "equatorial_localization_vs_B": loc_vs_B,
    }
    json.dump(part_a, open(f"{OUT_DIR}/partA_interior.json", "w"), indent=2)
    print(f"Part A finished in {time.time() - t0:.1f}s -> {OUT_DIR}/partA_interior.json")
    return part_a


def summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, spec_q, e_edges):
    """Extract crisp energy-band & rotational-phase RMS summary from Radon-Nikodym MC outputs."""
    bands = ["2-25 keV", "25-100 keV", "100-200 keV"]
    out = {
        "n_scat": int(nsc),
        "mean_rres_Rs": [float(x) for x in rres[:3]],
        "mean_tau_bundle": [float(x) for x in mtau[:3]],
        "mean_dtau_rel": [float(x) for x in dtau[:3]],
        "bands": {},
    }
    for ib, bname in enumerate(bands):
        all_r = rms_with_batch_se(ba_q[:, ib, :])
        n_rot = br_q.shape[2]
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
        # Also main-peak phase (highest flux) and secondary/leading-edge phase
        main_pk = max(rot_prof, key=lambda x: x["rel_flux"])
        out["bands"][bname] = {
            "angle_avg": all_r,
            "best_visible_phase": best_vis,
            "main_peak_phase": main_pk,
            "rot_profile": rot_prof,
        }
    # Fine energy-resolved RMS (angle-averaged)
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


def run_part_b():
    t0 = time.time()
    print("\n================ PART B: EXTERIOR ALFVÉN LOOP RESONANCE & 3D TIME-RETARDED RCS ================")
    # 1. Analytic TLK02 optical-depth limiting case + static omega->0 parity test (ell2 vs ell3)
    tlk = verify_tlk02_static_limit()
    print(f"TLK02 analytic test: tau={tlk['tau_tlk02_num']:.6f} vs exact pi/12={tlk['tau_tlk02_exact']:.6f} (rel err {tlk['rel_err']:.2e})")

    # Check static parity rule vs finite-frequency resonance!
    bvp_static_l2 = solve_dipole_alfven_bvp(0.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=5e-3, driver="ell2")
    bvp_static_l3 = solve_dipole_alfven_bvp(0.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=5e-3, driver="ell3")
    print(f"Static omega->0 parity test: max|dB/B0|(ell2)={bvp_static_l2['dBphi_max_over_B0'].max():.4e}, max|dB/B0|(ell3)={bvp_static_l3['dBphi_max_over_B0'].max():.4e} (Gabler+14 static selection rule!)")

    # 2. BVP grid convergence (+1 beyond 128x120: test 64x60, 128x120, 256x240)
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

    # Store full Alfvén resonance curves for plotting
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

    # 3. Monte-Carlo Convergence Table (+1 size beyond 1.6e6: test 1e5, 4e5, 1.6e6, 3.2e6 photons!)
    print("\n--- Part B Monte-Carlo Convergence (625 Hz ell=3, kT=11 keV, mult_pair=2.0, xi/R=6e-3, LT=ON) ---")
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
        sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee)
        row = {
            "n_photons": nph,
            "rms_25_100_avg": sm["bands"]["25-100 keV"]["angle_avg"]["rms1"],
            "se_25_100_avg": sm["bands"]["25-100 keV"]["angle_avg"]["se_rms1"],
            "rms_25_100_peak_vis": sm["bands"]["25-100 keV"]["best_visible_phase"]["rms1"],
            "se_25_100_peak_vis": sm["bands"]["25-100 keV"]["best_visible_phase"]["se_rms1"],
            "rms_100_200_avg": sm["bands"]["100-200 keV"]["angle_avg"]["rms1"],
            "se_100_200_avg": sm["bands"]["100-200 keV"]["angle_avg"]["se_rms1"],
            "rms_100_200_peak_vis": sm["bands"]["100-200 keV"]["best_visible_phase"]["rms1"],
            "se_100_200_peak_vis": sm["bands"]["100-200 keV"]["best_visible_phase"]["se_rms1"],
            "time_s": round(time.time() - tm, 2),
        }
        mc_conv.append(row)
        print(f"  N_ph={nph:7d}: 25-100 pk={100*row['rms_25_100_peak_vis']:.2f}+/-{100*row['se_25_100_peak_vis']:.2f}% | 100-200 avg={100*row['rms_100_200_avg']:.2f}+/-{100*row['se_100_200_avg']:.2f}% | 100-200 peak-vis={100*row['rms_100_200_peak_vis']:.2f}+/-{100*row['se_100_200_peak_vis']:.2f}% ({row['time_s']}s)")

    # 4. Main Science Suite at N_ph = 1.6e6 photons (canonical marginally optically thick RCS mult_pair=2.0, tau ~ 0.3-1.2!)
    print("\n--- Part B Main Science Suite (N_ph = 1.6e6 photons per case, mult_pair=2.0) ---")
    science_cases = [
        # (key, f_Hz, driver, xi_R, Q_ext, kT_keV, mult_pair, LT_on)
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
        sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee)
        sm["params"] = {"f_Hz": f_hz, "driver": drv, "xi_over_R": xi_r, "Q_ext": q_e, "kT_keV": kT, "mult_pair": mp, "LT_on": lt}
        sci_results[key] = sm
        b25 = sm["bands"]["25-100 keV"]["best_visible_phase"]
        b100 = sm["bands"]["100-200 keV"]["best_visible_phase"]
        a25 = sm["bands"]["25-100 keV"]["angle_avg"]
        a100 = sm["bands"]["100-200 keV"]["angle_avg"]
        print(f"  [{key:24s}] tau={np.round(mtau[:3],2)} | avg(25-100/100-200)={100*a25['rms1']:4.2f}/{100*a100['rms1']:5.2f}% | peak-vis: 25-100={100*b25['rms1']:5.2f}+/-{100*b25['se_rms1']:.2f}%, 100-200={100*b100['rms1']:5.2f}+/-{100*b100['se_rms1']:.2f}% (tot={100*b100['rms_tot']:5.2f}%)")

    # 5. Amplitude Scaling Sweep xi/R in {1e-3, 3e-3, 6e-3, 1.0e-2, 1.5e-2} at mult_pair=2.0 (N_ph=8e5)
    print("\n--- Part B Crustal Amplitude Scaling Sweep (N_ph = 8e5, mult_pair=2.0) ---")
    amp_sweep = []
    for xi_r in [1e-3, 3e-3, 6e-3, 1.0e-2, 1.5e-2]:
        row = {"xi_over_R": xi_r, "xi_meters": xi_r * 11700.0}
        for tag, f_hz, drv, kT_s, lt in [
            ("res625_ell3_hot11", 625.0, "ell3", 11.0, True),
            ("res625_ell3_cool4p5", 625.0, "ell3", 4.5, True),
            ("res1840_ell2_mid7p5", 1840.0, "ell2", 7.5, True),
            ("static_ell2_hot11", 0.0, "ell2", 11.0, False),
        ]:
            bvp = solve_dipole_alfven_bvp(f_hz, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=xi_r, driver=drv)
            sp_q, ba_q, br_q, ee, rres, mtau, dtau, nsc = run_time_retarded_rcs_mc_rn(
                800000, kT_s, 2.0e15, f_hz,
                bvp["R_max_grid"], bvp["u_grid"], bvp["dI_dpsi"].real.copy(), bvp["dI_dpsi"].imag.copy(),
                twist_bg_rad=0.5, beta_e=0.72, mult_pair=2.0,
                bundle_phi0=0.35, bundle_halfwidth_rad=1.0,
                fireball_th_deg=55.0, fireball_rad_deg=28.0, fireball_r_rs=1.35,
                enable_light_travel=lt, n_qpo_phase=16, n_rot_phase=12,
                inc_obs_deg=65.0, alpha_mag_deg=45.0, seed=404
            )
            sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee)
            row[tag] = {
                "rms_25_100_peak": sm["bands"]["25-100 keV"]["best_visible_phase"]["rms1"],
                "se_25_100_peak": sm["bands"]["25-100 keV"]["best_visible_phase"]["se_rms1"],
                "rms_100_200_peak": sm["bands"]["100-200 keV"]["best_visible_phase"]["rms1"],
                "rms_100_200_tot": sm["bands"]["100-200 keV"]["best_visible_phase"]["rms_tot"],
                "se_100_200_peak": sm["bands"]["100-200 keV"]["best_visible_phase"]["se_rms1"],
            }
        amp_sweep.append(row)
        print(f"  xi/R={xi_r:.1e} ({row['xi_meters']:5.1f} m): static(100-200)={100*row['static_ell2_hot11']['rms_100_200_peak']:4.2f}% | 625hot(100-200)={100*row['res625_ell3_hot11']['rms_100_200_peak']:5.2f}% | 625cool(25-100)={100*row['res625_ell3_cool4p5']['rms_25_100_peak']:5.2f}% | 1840(25-100/100-200)={100*row['res1840_ell2_mid7p5']['rms_25_100_peak']:4.2f}/{100*row['res1840_ell2_mid7p5']['rms_100_200_peak']:5.2f}%")

    # 6. Optical-Depth / Pair-Multiplicity Window Sweep (mult_pair in {0.5, 1.0, 2.0, 3.5, 6.0}, N_ph=8e5)
    print("\n--- Part B Optical-Depth / Pair-Multiplicity Window Sweep ---")
    mp_sweep = []
    bvp625_mp = solve_dipole_alfven_bvp(625.0, B_pole=2.0e15, Q_ext=10.0, xi_surf_over_R=6e-3, driver="ell3")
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
        sm = summarize_mc_run(ba_q, br_q, rres, mtau, dtau, nsc, sp_q, ee)
        r_mp = {
            "mult_pair": mp_v,
            "mean_tau_25_100": sm["mean_tau_bundle"][1],
            "mean_tau_100_200": sm["mean_tau_bundle"][2],
            "rms_25_100_peak": sm["bands"]["25-100 keV"]["best_visible_phase"]["rms1"],
            "se_25_100_peak": sm["bands"]["25-100 keV"]["best_visible_phase"]["se_rms1"],
            "rms_100_200_peak": sm["bands"]["100-200 keV"]["best_visible_phase"]["rms1"],
            "se_100_200_peak": sm["bands"]["100-200 keV"]["best_visible_phase"]["se_rms1"],
        }
        mp_sweep.append(r_mp)
        print(f"  M_pm={mp_v:3.1f}: tau(25-100/100-200)={r_mp['mean_tau_25_100']:.2f}/{r_mp['mean_tau_100_200']:.2f} | peak-vis rms: 25-100={100*r_mp['rms_25_100_peak']:.2f}%, 100-200={100*r_mp['rms_100_200_peak']:.2f}+/-{100*r_mp['se_100_200_peak']:.2f}%")

    part_b = {
        "tlk02_analytic_test": tlk,
        "static_parity_test": {
            "ell2_max_dB_over_B0": float(bvp_static_l2["dBphi_max_over_B0"].max()),
            "ell3_max_dB_over_B0": float(bvp_static_l3["dBphi_max_over_B0"].max()),
        },
        "bvp_convergence": bvp_conv,
        "mc_convergence": mc_conv,
        "bvp_resonance_spectra": bvp_spectra,
        "science_suite": sci_results,
        "amplitude_scaling": amp_sweep,
        "optical_depth_window": mp_sweep,
    }
    json.dump(part_b, open(f"{OUT_DIR}/partB_exterior.json", "w"), indent=2)
    print(f"Part B finished in {time.time() - t0:.1f}s -> {OUT_DIR}/partB_exterior.json")
    return part_b


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    t_start = time.time()
    run_part_a()
    run_part_b()
    print(f"\nALL PC-002295 COMPUTATIONS COMPLETED in {time.time() - t_start:.1f}s!")
