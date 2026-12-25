#!/usr/bin/env python3
"""Production scan for PC-013944: Layer-number limit of quarter-metal superconductivity
in rhombohedral n-layer graphene (n = 4..12, 16, 20, and n=32 surface-state limit).

Outputs:
  submission/PC-013944/results_scan.json       - full (n, D0, ne) Hartree+FS+Tier1+Tier2 summary
  submission/PC-013944/results_dynamical.json  - Tier 2 dynamical LGE (with/without Z, with/without g3)
                                                 + Tier 3 finite-Q + Tier 4 static RPA KL cross-check
  submission/PC-013944/results_convergence.json - k-grid, Hartree cutoff, Matsubara cutoff, n->inf checks
"""
import json, math, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from swmc_hartree import (
    solve_hartree, linear_u, band_observables, make_polar_kgrid,
    chiral_analytic_Bk2, HBAR_VS, G0_PH, GAMMA0, GAMMA1, A_GRAPHENE,
)
from pairing_solver import (
    solve_Tc_tier1, extract_symmetrized_fs, static_bcs_realistic,
    dynamical_phonon_lge_realistic, rpa_kl_static, single_particle_fs_obs,
)


K_TO_MEV = 1.0 / 11.60451812  # 1 K = 0.086173 meV
MEV_TO_MK = 11604.51812


def run_phase_b_and_c_scan(ns=(4, 5, 6, 7, 8, 9, 10, 12, 16, 20)):
    """Scan (n_e, D0) with self-consistent Hartree for each n; compute:
    - FS observables (rho_pair, B*k^2, Tr g / B, vF/vs, delta_TW, surface weight, gap)
    - Tier 1 circular-FS dynamical LGE Tc (constant g0, g0/sqrt(n/4), g0/n; no-Z and with-Z)
    - Tier 2 realistic static BCS LGE with exact Bloch form factors & trigonal-warping delta_k
    """
    D0_grid = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5]
    ne_grid = [0.15, 0.25, 0.40, 0.55, 0.70, 0.85, 1.00, 1.20, 1.45, 1.75, 2.10]  # 1e12 cm^-2

    all_rows = []
    per_n_opt = {}
    t_start = time.time()

    for n in ns:
        t_n = time.time()
        n_rows = []
        # For large n, slightly trim max_iter/grid only? No, keep uniform high accuracy!
        for D0 in D0_grid:
            for ne12 in ne_grid:
                ne_nm2 = ne12 * 0.01
                h = solve_hartree(n, D0, ne_nm2, eps_r=4.0, T_eV=0.001,
                                  k_cut=1.6, n_rin=36, n_rout=14, n_th=12,
                                  max_iter=70, tol=2e-5)
                u = h["u_eV"]
                fs = extract_symmetrized_fs(n, u, h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
                if fs["n_pts"] == 0:
                    continue
                sp = single_particle_fs_obs(n, u, h["mu_qm_eV"], n_th=36, r_max=0.68, n_r=260)

                kF_eq = math.sqrt(4.0 * math.pi * ne_nm2)
                O0_meV = math.sqrt(2.0) * HBAR_VS * kF_eq
                # Tier 1 uses TRUE single-particle FS rho0 and avg_Bk2 (faithful to 2512.23790)
                x = max(sp["avg_Bk2"], 0.0) if sp["rho0"] > 0 else max(fs["avg_Bk2"], 0.0)
                rho = sp["rho0"] if sp["rho0"] > 0 else fs["rho_pair"]

                # Tier 1 Tc for 3 acoustic-phonon coupling scalings (best over L=1,3,5)
                # (a) constant monolayer g0 (surface-localized acoustic phonon upper bound)
                # (b) intermediate g0 * (4/n)^0.5 (roughly matches 2610.18286 ~2x drop n=3->6)
                # (c) bulk-mode diluted g0 * (4/n) (normalized to n=4) and strict g0 / n
                g_map = {
                    "const_g0": G0_PH,
                    "sqrt_n": G0_PH * math.sqrt(4.0 / n),
                    "inv_n": G0_PH / n,
                    "inv_n_norm4": G0_PH * (4.0 / n),
                }
                t1 = {}
                for gname, gv in g_map.items():
                    lam = gv * rho
                    # Check L = 1, 3, 5 (note for large x > 6 only check best L ~ odd nearest x)
                    cand_Ls = [1, 3, 5] if x < 5.5 else [3, 5, 7]
                    best_tc_mK = 0.0
                    best_L = None
                    for L in cand_Ls:
                        tc_rel = solve_Tc_tier1(L, x, lam, with_Z=False, T_min=1e-4, T_max=0.3, Lambda_over_O0=5.5, N_cap=20000)
                        if tc_rel is not None:
                            tc_mK = tc_rel * O0_meV * MEV_TO_MK
                            if tc_mK > best_tc_mK:
                                best_tc_mK = tc_mK
                                best_L = L
                    t1[gname] = {"lam": float(lam), "Tc_mK": float(best_tc_mK), "best_L": best_L}

                # Tier 2 realistic static BCS with exact Bloch form factors & trigonal-warping delta_k
                sb_const = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
                sb_invn = static_bcs_realistic(fs, G0_PH / n, T_min=1e-7, T_max=0.05)
                sb_invn4 = static_bcs_realistic(fs, G0_PH * (4.0 / n), T_min=1e-7, T_max=0.05)
                sb_sqrt = static_bcs_realistic(fs, G0_PH * math.sqrt(4.0 / n), T_min=1e-7, T_max=0.05)

                row = {
                    "n": n, "D0_V_nm": D0, "ne_1e12": ne12, "kF_eq": kF_eq, "O0_meV": O0_meV,
                    "V_outer_meV": h["V_outer_meV"], "V_avg_meV": h["V_avg_per_layer_meV"],
                    "V_surf_meV": h["V_surf_meV"], "direct_gap_meV": h["direct_gap_meV"],
                    "ef_minus_vb_meV": h["ef_minus_vb_meV"], "hartree_conv": h["converged"],
                    "topology": fs["topology"], "sp_topo": sp["sp_topo"], "n_pts": fs["n_pts"],
                    "rho_sp": sp["rho0"], "avg_Bk2_sp": sp["avg_Bk2"],
                    "rho_pair": fs["rho_pair"], "avg_Bk2": fs["avg_Bk2"], "avg_Trg_B": fs["avg_Trg_B"],
                    "avg_vF_vs": sp["avg_vF_vs"] if sp["rho0"] > 0 else fs["avg_vF_vs"],
                    "avg_delta_meV": fs["avg_delta_meV"],
                    "max_delta_meV": fs["max_delta_meV"], "avg_sbot": sp["avg_sbot"] if sp["rho0"] > 0 else fs["avg_sbot"],
                    "max_r": fs["max_r"], "min_r": fs["min_r"],
                    "tier1": t1,
                    "tier2_static": {
                        "const_g0": {
                            "Tc_mK": sb_const["Tc_best_mK"], "best_m": sb_const["best_irrep"],
                            "lam0": {k: v["lambda0"] for k, v in sb_const["irreps"].items()},
                        },
                        "sqrt_n": {
                            "Tc_mK": sb_sqrt["Tc_best_mK"], "best_m": sb_sqrt["best_irrep"],
                            "lam0": {k: v["lambda0"] for k, v in sb_sqrt["irreps"].items()},
                        },
                        "inv_n_norm4": {
                            "Tc_mK": sb_invn4["Tc_best_mK"], "best_m": sb_invn4["best_irrep"],
                            "lam0": {k: v["lambda0"] for k, v in sb_invn4["irreps"].items()},
                        },
                        "inv_n": {
                            "Tc_mK": sb_invn["Tc_best_mK"], "best_m": sb_invn["best_irrep"],
                            "lam0": {k: v["lambda0"] for k, v in sb_invn["irreps"].items()},
                        },
                    },
                }
                n_rows.append(row)
                all_rows.append(row)

        # Summarize optima for this n (both all points and strictly single-FS & gapped points!)
        def best_of(rows_sub, key_fn):
            if not rows_sub:
                return None
            r = max(rows_sub, key=key_fn)
            return {"D0": r["D0_V_nm"], "ne": r["ne_1e12"], "val": key_fn(r),
                    "topo": r["topology"], "sp_topo": r["sp_topo"],
                    "Bk2": r["avg_Bk2"], "Bk2_sp": r["avg_Bk2_sp"],
                    "rho": r["rho_pair"], "rho_sp": r["rho_sp"],
                    "delta_meV": r["avg_delta_meV"], "gap_meV": r["direct_gap_meV"],
                    "Trg_B": r["avg_Trg_B"], "vF_vs": r["avg_vF_vs"], "sbot": r["avg_sbot"]}

        gapped_rows = [r for r in n_rows if r["direct_gap_meV"] > 2.0 and r["ef_minus_vb_meV"] > 2.0]
        single_rows = [r for r in gapped_rows if r["sp_topo"] == "single"]

        per_n_opt[str(n)] = {
            "n_points": len(n_rows),
            "n_gapped": len(gapped_rows),
            "n_single_gapped": len(single_rows),
            "max_rho_gapped": best_of(gapped_rows, lambda r: r["rho_pair"]),
            "max_Bk2_single": best_of(single_rows, lambda r: r["avg_Bk2"]),
            "max_Bk2_gapped": best_of(gapped_rows, lambda r: r["avg_Bk2"]),
            "tier1_const_g0_all": best_of(gapped_rows, lambda r: r["tier1"]["const_g0"]["Tc_mK"]),
            "tier1_const_g0_single": best_of(single_rows, lambda r: r["tier1"]["const_g0"]["Tc_mK"]),
            "tier1_sqrt_n_all": best_of(gapped_rows, lambda r: r["tier1"]["sqrt_n"]["Tc_mK"]),
            "tier1_inv_n_norm4_all": best_of(gapped_rows, lambda r: r["tier1"]["inv_n_norm4"]["Tc_mK"]),
            "tier1_inv_n_all": best_of(gapped_rows, lambda r: r["tier1"]["inv_n"]["Tc_mK"]),
            "tier2_const_g0_all": best_of(gapped_rows, lambda r: r["tier2_static"]["const_g0"]["Tc_mK"]),
            "tier2_const_g0_single": best_of(single_rows, lambda r: r["tier2_static"]["const_g0"]["Tc_mK"]),
            "tier2_sqrt_n_all": best_of(gapped_rows, lambda r: r["tier2_static"]["sqrt_n"]["Tc_mK"]),
            "tier2_inv_n_norm4_all": best_of(gapped_rows, lambda r: r["tier2_static"]["inv_n_norm4"]["Tc_mK"]),
            "tier2_inv_n_all": best_of(gapped_rows, lambda r: r["tier2_static"]["inv_n"]["Tc_mK"]),
            "tier2_lam0_const_all": best_of(gapped_rows, lambda r: max(r["tier2_static"]["const_g0"]["lam0"].values())),
            "tier2_lam0_invn_all": best_of(gapped_rows, lambda r: max(r["tier2_static"]["inv_n"]["lam0"].values())),
        }
        t1c = per_n_opt[str(n)]["tier1_const_g0_all"]
        t1i = per_n_opt[str(n)]["tier1_inv_n_norm4_all"]
        t2c = per_n_opt[str(n)]["tier2_const_g0_all"]
        t2i = per_n_opt[str(n)]["tier2_inv_n_norm4_all"]
        t2s = per_n_opt[str(n)]["tier2_const_g0_single"]
        print(f"n={n:2d} ({time.time()-t_n:4.1f}s) | gapped={len(gapped_rows):2d} single={len(single_rows):2d} | "
              f"T1(g0)={t1c['val']:8.1f} mK (Bk2={t1c['Bk2_sp']:.2f}) T1(4g0/n)={t1i['val']:7.1f} mK | "
              f"T2(g0)={t2c['val']:8.1f} mK [single={t2s['val'] if t2s else 0:7.1f}] T2(4g0/n)={t2i['val']:7.1f} mK", flush=True)

    out = {"ns": list(ns), "D0_grid": D0_grid, "ne_grid": ne_grid, "per_n_opt": per_n_opt, "rows": all_rows}
    with open("submission/PC-013944/results_scan.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results_scan.json in {time.time() - t_start:.1f}s\n")
    return out


def run_surface_limit_and_refinement(scan):
    """Run targeted follow-ups on the optimal points for n = 4, 5, 6, 7, 8, 10, 12, 16, 20, 32:
    1. Tier 1 WITH Eliashberg normal-state Z(omega_n) (both full and static-excluded)
    2. Tier 2 realistic FULL dynamical phonon LGE (with & without Z, with & without g3 trigonal warping!)
    3. Tier 3 finite-Q pair-momentum check (testing if Q != 0 rescues Tc from trigonal-warping mismatch!)
    4. Tier 4 static RPA-screened Coulomb (Kohn-Luttinger) cross-check at representative optima
    5. Fixed-(D0, ne) asymptotic approach to n -> infinity (n=4..32) + chiral analytic check
    """
    t0 = time.time()
    out = {"Z_effect": [], "dynamical_realistic": [], "finite_Q": [], "rpa_kl": [], "fixed_D0_ne_limit": []}

    # 1. Fixed (D0, ne) sequence showing exact saturation into surface-state limit!
    for D0, ne12 in [(0.8, 0.55), (1.0, 0.85), (1.2, 1.20)]:
        seq = []
        for n in (4, 5, 6, 7, 8, 10, 12, 16, 20, 32):
            h = solve_hartree(n, D0, ne12 * 0.01, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, max_iter=80, tol=1e-5)
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
            if fs["n_pts"] == 0:
                continue
            sb_c = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            sb_no_g3_fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300, include_g3=False)
            sb_no_g3 = static_bcs_realistic(sb_no_g3_fs, G0_PH, T_min=1e-7, T_max=0.05) if sb_no_g3_fs["n_pts"] > 0 else None
            seq.append({
                "n": n, "V_surf_meV": h["V_surf_meV"], "V_outer_meV": h["V_outer_meV"],
                "gap_meV": h["direct_gap_meV"], "ef_vb_meV": h["ef_minus_vb_meV"],
                "topo": fs["topology"], "rho_pair": fs["rho_pair"],
                "avg_Bk2": fs["avg_Bk2"], "avg_Trg_B": fs["avg_Trg_B"],
                "avg_delta_meV": fs["avg_delta_meV"], "avg_sbot": fs["avg_sbot"],
                "avg_vF_vs": fs["avg_vF_vs"],
                "lam0_best_g0": max(sb_c["irreps"][k]["lambda0"] for k in sb_c["irreps"]),
                "Tc_static_g0_mK": sb_c["Tc_best_mK"],
                "best_m": sb_c["best_irrep"],
                "Tc_no_g3_g0_mK": sb_no_g3["Tc_best_mK"] if sb_no_g3 else None,
                "lam0_no_g3_g0": max(sb_no_g3["irreps"][k]["lambda0"] for k in sb_no_g3["irreps"]) if sb_no_g3 else None,
            })
        v0 = math.sqrt(3) / 2.0 * A_GRAPHENE * GAMMA0
        kF = math.sqrt(4.0 * math.pi * ne12 * 0.01)
        r_ch = v0 * kF / GAMMA1
        out["fixed_D0_ne_limit"].append({
            "D0": D0, "ne_1e12": ne12, "kF_eq": kF, "r_chiral": r_ch,
            "chiral_inf_Bk2": float(chiral_analytic_Bk2(None, [r_ch])[0]),
            "seq": seq,
        })
        print(f"Fixed (D0={D0}, ne={ne12}): chiral_inf Bk2={float(chiral_analytic_Bk2(None, [r_ch])[0]):.3f} | "
              f"n=4..32 Bk2={[round(s['avg_Bk2'],2) for s in seq]} | Tc_g0_mK={[round(s['Tc_static_g0_mK'],1) for s in seq]}")

    # 2. Tier 1 with Eliashberg Z(omega_n) at the optimal (D0, ne) of each n
    print("\n=== Tier 1 with Eliashberg Z(omega_n) ===")
    for n in (4, 5, 6, 7, 8, 9, 10, 12, 16, 20):
        opt = scan["per_n_opt"][str(n)]["tier1_const_g0_all"]
        if not opt:
            continue
        x = max(opt["Bk2_sp"], 0.0) if opt["rho_sp"] > 0 else max(opt["Bk2"], 0.0)
        rho = opt["rho_sp"] if opt["rho_sp"] > 0 else opt["rho"]
        O0_meV = math.sqrt(2.0) * HBAR_VS * math.sqrt(4.0 * math.pi * opt["ne"] * 0.01)
        row = {"n": n, "D0": opt["D0"], "ne": opt["ne"], "Bk2": x, "rho": rho, "O0_meV": O0_meV}
        for gname, gv in [("const_g0", G0_PH), ("sqrt_n", G0_PH * math.sqrt(4.0 / n)), ("inv_n_norm4", G0_PH * (4.0 / n))]:
            lam = gv * rho
            # Best L among 1, 3, 5
            res_g = {}
            for tag, wz, ex0 in [("noZ", False, False), ("Z_no_static", True, True), ("Z_full", True, False)]:
                best_tc = 0.0; best_L = None
                for L in (1, 3, 5):
                    tc_rel = solve_Tc_tier1(L, x, lam, with_Z=wz, exclude_static_Z=ex0,
                                            T_min=1.5e-4, T_max=0.3, Lambda_over_O0=5.5, N_cap=16000)
                    if tc_rel is not None and tc_rel * O0_meV * MEV_TO_MK > best_tc:
                        best_tc = tc_rel * O0_meV * MEV_TO_MK
                        best_L = L
                res_g[tag] = {"Tc_mK": best_tc, "best_L": best_L}
            row[gname] = {"lam": lam, **res_g}
        out["Z_effect"].append(row)
        print(f"n={n:2d} (lam={row['const_g0']['lam']:.2f}, Bk2={x:.2f}): "
              f"noZ={row['const_g0']['noZ']['Tc_mK']:7.1f} mK, "
              f"Z(no0)={row['const_g0']['Z_no_static']['Tc_mK']:7.1f} mK, "
              f"Z(full)={row['const_g0']['Z_full']['Tc_mK']:7.1f} mK | "
              f"4g0/n Z(no0)={row['inv_n_norm4']['Z_no_static']['Tc_mK']:6.1f} mK")

    # 3. Tier 2 realistic FULL dynamical phonon LGE (exact Bloch form factors + delta_TW + optional Z)
    print("\n=== Tier 2 Realistic Dynamical Phonon LGE (n=4,6,8,10,12,16) ===")
    for n in (4, 6, 8, 10, 12, 16):
        opt = scan["per_n_opt"][str(n)]["tier2_const_g0_all"]
        if not opt:
            continue
        h = solve_hartree(n, opt["D0"], opt["ne"] * 0.01, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, tol=1e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
        # Find Tc bracket or evaluate eigenvalues at T = 0.02, 0.05, 0.1, 0.2, 0.5, 1.0 K for g0 and 4*g0/n
        rec = {"n": n, "D0": opt["D0"], "ne": opt["ne"], "topo": fs["topology"],
               "Bk2": fs["avg_Bk2"], "rho": fs["rho_pair"], "avg_delta_meV": fs["avg_delta_meV"], "evals": {}}
        for gname, gv in [("const_g0", G0_PH), ("inv_n_norm4", G0_PH * (4.0 / n))]:
            res_t = {}
            for T_K in (0.1, 0.3, 1.0, 3.0):
                T_eV = T_K * K_TO_MEV * 1e-3
                # Check all 3 C3 irreps without Z (fast) and best irrep with Z
                ev_m = {}
                for m in (0, 1, -1):
                    ev, info = dynamical_phonon_lge_realistic(fs, gv, T_eV, m_irrep=m, Lambda_over_O0=5.5,
                                                              with_Z=False, n_omega_cap=220, use_exact_delta=True)
                    ev_m[str(m)] = ev
                bm = int(max(ev_m, key=lambda k: ev_m[k]))
                ev_z, _ = dynamical_phonon_lge_realistic(fs, gv, T_eV, m_irrep=bm, Lambda_over_O0=5.5,
                                                         with_Z=True, n_omega_cap=220, use_exact_delta=True)
                res_t[f"{T_K}K"] = {"noZ": ev_m, "best_m": bm, "with_Z_best": ev_z, "Nh": info["Nh"], "Lam_O0": info["Lambda_actual_over_O0"]}
            rec["evals"][gname] = res_t
        out["dynamical_realistic"].append(rec)
        e0 = rec["evals"]["const_g0"]["0.1K"]
        e1 = rec["evals"]["inv_n_norm4"]["0.1K"]
        print(f"n={n:2d} ({opt['D0']},{opt['ne']},{fs['topology']}): "
              f"0.1K g0 max={max(e0['noZ'].values()):.3f} (m={e0['best_m']}, Z={e0['with_Z_best']:.3f}, Nh={e0['Nh']}) | "
              f"4g0/n max={max(e1['noZ'].values()):.3f} (Z={e1['with_Z_best']:.3f})")

    # 4. Tier 3 finite-Q check at n=4, 6, 8, 10, 12 (search small Q along 0 deg and 60 deg)
    print("\n=== Tier 3 Finite-Q check (trigonal-warping rescue test) ===")
    for n in (4, 6, 8, 10, 12):
        # Pick a point with significant delta_TW near optimum
        cand = [r for r in scan["rows"] if r["n"] == n and r["direct_gap_meV"] > 2.0 and r["avg_delta_meV"] > 0.3]
        if not cand:
            continue
        r = max(cand, key=lambda x: x["rho_pair"])
        h = solve_hartree(n, r["D0_V_nm"], r["ne_1e12"] * 0.01, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, tol=1e-5)
        q_list = [(0.0, 0.0)]
        for qm in (0.005, 0.01, 0.02, 0.04, 0.07):
            q_list.append((qm, 0.0))
            q_list.append((-qm, 0.0))
        q_res = []
        for Q in q_list:
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300, Q=Q)
            if fs["n_pts"] == 0:
                continue
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            q_res.append({"Q": list(Q), "Tc_mK": sb["Tc_best_mK"], "avg_delta_meV": fs["avg_delta_meV"],
                          "lam0_best": max(v["lambda0"] for v in sb["irreps"].values()), "topo": fs["topology"]})
        q0 = q_res[0]
        qb = max(q_res, key=lambda x: x["Tc_mK"])
        out["finite_Q"].append({"n": n, "D0": r["D0_V_nm"], "ne": r["ne_1e12"], "Q0": q0, "Q_best": qb, "scan": q_res})
        print(f"n={n:2d} ({r['D0_V_nm']},{r['ne_1e12']}): Q=0 Tc={q0['Tc_mK']:.1f} mK (d={q0['avg_delta_meV']:.2f} meV) "
              f"-> best Q={qb['Q']} Tc={qb['Tc_mK']:.1f} mK (d={qb['avg_delta_meV']:.2f} meV)")

    # 5. Tier 4 static RPA-screened Coulomb (Kohn-Luttinger) cross-check
    print("\n=== Tier 4 Static RPA-screened Coulomb (Kohn-Luttinger) cross-check ===")
    for n in (4, 6, 8, 10, 12, 16):
        opt = scan["per_n_opt"][str(n)]["tier2_const_g0_single"] or scan["per_n_opt"][str(n)]["tier2_const_g0_all"]
        if not opt:
            continue
        h = solve_hartree(n, opt["D0"], opt["ne"] * 0.01, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, tol=1e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
        kl = rpa_kl_static(fs, n, h["u_eV"], h["mu_qm_eV"], eps=5.0, d_M=30.0)
        out["rpa_kl"].append({"n": n, "D0": opt["D0"], "ne": opt["ne"], "topo": fs["topology"],
                              "Bk2": fs["avg_Bk2"], "rho": fs["rho_pair"], **kl})
        print(f"n={n:2d} ({opt['D0']},{opt['ne']},{fs['topology']}): lambda_KL={kl['lambda_best']:.4f} (best m={kl['best_irrep']}, irreps={kl['irreps']})")

    with open("submission/PC-013944/results_dynamical.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results_dynamical.json in {time.time() - t0:.1f}s")
    return out


def run_convergence_checks(scan):
    """Run one grid/cutoff BEYOND what we rely on:
    1. Hartree k-grid & k_cut convergence (n=8, 12)
    2. FS angular mesh convergence n_th = 48, 72, 108, 144 (n=6, 10)
    3. Dynamical LGE cutoff convergence Lambda/O0 = 5.5, 8.0, 11.0 (n=8)
    4. Exact band/layer convergence n=16, 20, 32, 40 at fixed (D0=1.0, ne=0.85)
    """
    t0 = time.time()
    out = {"hartree": [], "fs_mesh": [], "dyn_cutoff": [], "surface_conv": [], "eps_r_sens": []}

    print("\n=== Convergence checks ===")
    for n in (8, 12):
        for cfg in [
            {"k_cut": 1.6, "n_rin": 36, "n_rout": 14, "n_th": 12},
            {"k_cut": 1.6, "n_rin": 54, "n_rout": 20, "n_th": 18},
            {"k_cut": 2.2, "n_rin": 54, "n_rout": 28, "n_th": 18},
        ]:
            h = solve_hartree(n, 0.8, 0.008, eps_r=4.0, T_eV=0.001, tol=1e-5, **cfg)
            out["hartree"].append({"n": n, **cfg, "V_outer_meV": h["V_outer_meV"],
                                   "V_surf_meV": h["V_surf_meV"], "gap_meV": h["direct_gap_meV"]})
            print(f"  Hartree n={n} k_cut={cfg['k_cut']} n_rin={cfg['n_rin']} n_th={cfg['n_th']}: "
                  f"V_outer={h['V_outer_meV']:.3f}, V_surf={h['V_surf_meV']:.3f}, gap={h['direct_gap_meV']:.3f}")

    for n, D0, ne in [(6, 0.8, 0.008), (10, 1.0, 0.0085)]:
        h = solve_hartree(n, D0, ne, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, tol=1e-5)
        for nth in (48, 72, 108, 144):
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=nth, r_max=0.68, n_r=360)
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            out["fs_mesh"].append({"n": n, "n_th": nth, "n_pts": fs["n_pts"], "rho": fs["rho_pair"],
                                   "Bk2": fs["avg_Bk2"], "lam0_1": sb["irreps"]["1"]["lambda0"],
                                   "lam0_0": sb["irreps"]["0"]["lambda0"], "Tc_mK": sb["Tc_best_mK"]})
            print(f"  FS mesh n={n} n_th={nth:3d}: rho={fs['rho_pair']:.4f}, Bk2={fs['avg_Bk2']:.4f}, "
                  f"lam0(1)={sb['irreps']['1']['lambda0']:.4f}, Tc={sb['Tc_best_mK']:.2f} mK")

    h8 = solve_hartree(8, 1.0, 0.0085, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, tol=1e-5)
    fs8 = extract_symmetrized_fs(8, h8["u_eV"], h8["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
    for Lam in (3.5, 5.5, 8.0, 11.0):
        ev, info = dynamical_phonon_lge_realistic(fs8, G0_PH, 0.0002, m_irrep=1, Lambda_over_O0=Lam, n_omega_cap=400)
        out["dyn_cutoff"].append({"Lambda_O0": Lam, "ev": ev, **info})
        print(f"  Dyn cutoff n=8 (T=0.2 meV) Lam/O0={Lam}: actual={info['Lambda_actual_over_O0']:.2f}, Nh={info['Nh']}, ev={ev:.5f}")

    # Background dielectric sensitivity eps_r = 2.5, 4.0, 5.5
    for n in (4, 8, 12):
        for eps_r in (2.5, 4.0, 5.5):
            h = solve_hartree(n, 0.8, 0.008, eps_r=eps_r, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, tol=1e-5)
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05) if fs["n_pts"] > 0 else None
            out["eps_r_sens"].append({"n": n, "eps_r": eps_r, "V_surf_meV": h["V_surf_meV"],
                                      "gap_meV": h["direct_gap_meV"], "Bk2": fs["avg_Bk2"] if fs["n_pts"] else None,
                                      "rho": fs["rho_pair"] if fs["n_pts"] else None,
                                      "Tc_mK": sb["Tc_best_mK"] if sb else None})
            print(f"  eps_r sens n={n:2d} eps_r={eps_r}: V_surf={h['V_surf_meV']:.2f}, gap={h['direct_gap_meV']:.2f}, "
                  f"Bk2={fs['avg_Bk2']:.3f}, Tc={sb['Tc_best_mK']:.1f} mK")

    # Surface limit n=12, 16, 20, 32, 40 at fixed (D0=1.0, ne=0.85)
    for n in (12, 16, 20, 32, 40):
        h = solve_hartree(n, 1.0, 0.0085, eps_r=4.0, T_eV=0.001, n_rin=40, n_rout=16, n_th=12, max_iter=80, tol=1e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=300)
        sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
        out["surface_conv"].append({"n": n, "V_surf_meV": h["V_surf_meV"], "gap_meV": h["direct_gap_meV"],
                                    "rho": fs["rho_pair"], "Bk2": fs["avg_Bk2"], "sbot": fs["avg_sbot"],
                                    "Tc_mK": sb["Tc_best_mK"]})
        print(f"  Surface conv n={n:2d}: V_surf={h['V_surf_meV']:.2f}, gap={h['direct_gap_meV']:.2f}, "
              f"Bk2={fs['avg_Bk2']:.4f}, rho={fs['rho_pair']:.3f}, sbot={fs['avg_sbot']:.4f}, Tc={sb['Tc_best_mK']:.1f} mK")

    with open("submission/PC-013944/results_convergence.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results_convergence.json in {time.time() - t0:.1f}s")
    return out


if __name__ == "__main__":
    scan = run_phase_b_and_c_scan()
    run_surface_limit_and_refinement(scan)
    run_convergence_checks(scan)
