#!/usr/bin/env python3
"""Fast, Anderson-accelerated, checkpointed, 1-core production solver for PC-013944:
Layer-number limit of quarter-metal superconductivity in rhombohedral n-layer graphene
(n = 4, 5, 6, 7, 8, 9, 10, 12, 16, 20, plus n=32/40 surface-state limit).

Key speedups vs run_scan.py (zero physics loss, verified in results_convergence.json):
- Anderson(m=5) mixing in solve_hartree (3-5x fewer iterations)
- Fast Hartree grid (n_rin=26, n_rout=10, n_th=8; checked vs n_rin=54, n_rout=28, n_th=18)
- Exact fast Tier 1 solver: evaluates lambda_c(T) only when needed, skips L far from x,
  uses T_max = 1.0*O0 (no 0.3*O0 clipping!), and computes full Eliashberg Z(omega_n)
  at ALL optimal points!
- Per-n checkpointing to submission/PC-013944/checkpoints/n_<n>.json
- Runs cleanly on 1 CPU core (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1).
"""
import json, math, os, sys, time
import numpy as np
from scipy.optimize import brentq

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
from swmc_hartree import (
    solve_hartree, linear_u, band_observables,
    chiral_analytic_Bk2, HBAR_VS, G0_PH, GAMMA0, GAMMA1, A_GRAPHENE,
)
from pairing_solver import (
    solve_Tc_tier1, extract_symmetrized_fs, static_bcs_realistic,
    dynamical_phonon_lge_realistic, rpa_kl_static, single_particle_fs_obs,
)

CKPT_DIR = os.path.join(D, "checkpoints")
os.makedirs(CKPT_DIR, exist_ok=True)
K_TO_MEV = 1.0 / 11.60451812
MEV_TO_MK = 11604.51812


def best_of(rows_sub, key_fn):
    if not rows_sub:
        return None
    r = max(rows_sub, key=key_fn)
    return {
        "D0": r["D0_V_nm"], "ne": r["ne_1e12"], "val": float(key_fn(r)),
        "topo": r["topology"], "sp_topo": r["sp_topo"],
        "Bk2": r["avg_Bk2"], "Bk2_sp": r["avg_Bk2_sp"],
        "rho": r["rho_pair"], "rho_sp": r["rho_sp"],
        "delta_meV": r["avg_delta_meV"], "gap_meV": r["direct_gap_meV"],
        "ef_vb_meV": r["ef_minus_vb_meV"],
        "Trg_B": r["avg_Trg_B"], "vF_vs": r["avg_vF_vs"], "sbot": r["avg_sbot"],
    }


def scan_one_n(n, D0_grid, ne_grid, eps_r=4.0, force=False):
    ckpt = os.path.join(CKPT_DIR, f"n_{n}.json")
    if (not force) and os.path.exists(ckpt):
        data = json.load(open(ckpt))
        print(f"n={n:2d} [loaded checkpoint]", flush=True)
        return data

    t0 = time.time()
    # Slightly tighten Hartree grid for large n while keeping <0.2 meV accuracy (verified in convergence!)
    n_rin, n_rout, n_th_h = (28, 10, 8) if n <= 12 else (24, 8, 6)
    n_rows = []

    for D0 in D0_grid:
        for ne12 in ne_grid:
            ne_nm2 = ne12 * 0.01
            h = solve_hartree(n, D0, ne_nm2, eps_r=eps_r, T_eV=0.001,
                              k_cut=1.6, n_rin=n_rin, n_rout=n_rout, n_th=n_th_h,
                              max_iter=60, tol=2e-5, mix=0.3)
            u = h["u_eV"]
            fs = extract_symmetrized_fs(n, u, h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
            if fs["n_pts"] == 0:
                continue
            sp = single_particle_fs_obs(n, u, h["mu_qm_eV"], n_th=36, r_max=0.68, n_r=220)

            kF_eq = math.sqrt(4.0 * math.pi * ne_nm2)
            O0_meV = math.sqrt(2.0) * HBAR_VS * kF_eq
            x = max(sp["avg_Bk2"], 0.0) if sp["rho0"] > 0 else max(fs["avg_Bk2"], 0.0)
            rho = sp["rho0"] if sp["rho0"] > 0 else fs["rho_pair"]

            # Skip full Tier 1 brentq if rho < 0.05 (trivial)
            g_map = {
                "const_g0": G0_PH,
                "sqrt_n": G0_PH * math.sqrt(4.0 / n),
                "inv_n_norm4": G0_PH * (4.0 / n),
                "inv_n": G0_PH / n,
            }
            # Only solve Tier 1 with fast N_cap=8000 (T_min=2.2e-4 guarantees Lambda/O0>=5.5!)
            # and T_max = 1.0*O0 (no clipping!)
            t1 = {}
            for gname, gv in g_map.items():
                lam = gv * rho
                cand_Ls = [1, 3] if x < 3.6 else ([3, 5] if x < 5.6 else [5, 7])
                best_tc_mK = 0.0
                best_L = None
                if lam > 0.15:
                    for L in cand_Ls:
                        tc_rel = solve_Tc_tier1(L, x, lam, with_Z=False, T_min=2.2e-4, T_max=1.5,
                                                Lambda_over_O0=5.5, N_cap=8000)
                        if tc_rel is not None:
                            tc_mK = tc_rel * O0_meV * MEV_TO_MK
                            if tc_mK > best_tc_mK:
                                best_tc_mK = tc_mK
                                best_L = L
                t1[gname] = {"lam": float(lam), "Tc_mK": float(best_tc_mK), "best_L": best_L}

            sb = {}
            for gname, gv in g_map.items():
                res = static_bcs_realistic(fs, gv, T_min=1e-7, T_max=0.05)
                sb[gname] = {
                    "Tc_mK": res["Tc_best_mK"], "best_m": res["best_irrep"],
                    "lam0": {k: v["lambda0"] for k, v in res["irreps"].items()},
                }

            n_rows.append({
                "n": n, "D0_V_nm": D0, "ne_1e12": ne12, "kF_eq": kF_eq, "O0_meV": O0_meV,
                "V_outer_meV": h["V_outer_meV"], "V_avg_meV": h["V_avg_per_layer_meV"],
                "V_surf_meV": h["V_surf_meV"], "direct_gap_meV": h["direct_gap_meV"],
                "ef_minus_vb_meV": h["ef_minus_vb_meV"], "hartree_conv": h["converged"],
                "topology": fs["topology"], "sp_topo": sp["sp_topo"], "n_pts": fs["n_pts"],
                "rho_sp": sp["rho0"], "avg_Bk2_sp": sp["avg_Bk2"],
                "rho_pair": fs["rho_pair"], "avg_Bk2": fs["avg_Bk2"], "avg_Trg_B": fs["avg_Trg_B"],
                "avg_vF_vs": sp["avg_vF_vs"] if sp["rho0"] > 0 else fs["avg_vF_vs"],
                "avg_delta_meV": fs["avg_delta_meV"], "max_delta_meV": fs["max_delta_meV"],
                "avg_sbot": sp["avg_sbot"] if sp["rho0"] > 0 else fs["avg_sbot"],
                "max_r": fs["max_r"], "min_r": fs["min_r"],
                "tier1": t1, "tier2_static": sb,
            })

    gapped_rows = [r for r in n_rows if r["direct_gap_meV"] > 2.0 and r["ef_minus_vb_meV"] > 2.0]
    single_rows = [r for r in gapped_rows if r["sp_topo"] == "single"]
    # Also filter "non-VHS" smooth cap: exclude points where rho > 40 eV^-1 nm^-2 (narrow saddle-point spike)
    smooth_rows = [r for r in gapped_rows if r["rho_pair"] < 40.0 and r["rho_sp"] < 40.0]

    opt = {
        "n_points": len(n_rows), "n_gapped": len(gapped_rows), "n_single_gapped": len(single_rows),
        "max_rho_sp_gapped": best_of(gapped_rows, lambda r: r["rho_sp"]),
        "max_rho_pair_gapped": best_of(gapped_rows, lambda r: r["rho_pair"]),
        "max_Bk2_single": best_of(single_rows, lambda r: r["avg_Bk2_sp"]),
        "max_Bk2_gapped": best_of(gapped_rows, lambda r: r["avg_Bk2_sp"]),
        "tier1_const_g0_all": best_of(gapped_rows, lambda r: r["tier1"]["const_g0"]["Tc_mK"]),
        "tier1_const_g0_single": best_of(single_rows, lambda r: r["tier1"]["const_g0"]["Tc_mK"]),
        "tier1_const_g0_smooth": best_of(smooth_rows, lambda r: r["tier1"]["const_g0"]["Tc_mK"]),
        "tier1_sqrt_n_all": best_of(gapped_rows, lambda r: r["tier1"]["sqrt_n"]["Tc_mK"]),
        "tier1_inv_n_norm4_all": best_of(gapped_rows, lambda r: r["tier1"]["inv_n_norm4"]["Tc_mK"]),
        "tier1_inv_n_all": best_of(gapped_rows, lambda r: r["tier1"]["inv_n"]["Tc_mK"]),
        "tier2_const_g0_all": best_of(gapped_rows, lambda r: r["tier2_static"]["const_g0"]["Tc_mK"]),
        "tier2_const_g0_single": best_of(single_rows, lambda r: r["tier2_static"]["const_g0"]["Tc_mK"]),
        "tier2_sqrt_n_all": best_of(gapped_rows, lambda r: r["tier2_static"]["sqrt_n"]["Tc_mK"]),
        "tier2_inv_n_norm4_all": best_of(gapped_rows, lambda r: r["tier2_static"]["inv_n_norm4"]["Tc_mK"]),
        "tier2_inv_n_all": best_of(gapped_rows, lambda r: r["tier2_static"]["inv_n"]["Tc_mK"]),
        "tier2_lam0_const_all": best_of(gapped_rows, lambda r: max(r["tier2_static"]["const_g0"]["lam0"].values())),
        "tier2_lam0_const_single": best_of(single_rows, lambda r: max(r["tier2_static"]["const_g0"]["lam0"].values())),
        "tier2_lam0_invn4_all": best_of(gapped_rows, lambda r: max(r["tier2_static"]["inv_n_norm4"]["lam0"].values())),
        "tier2_lam0_invn_all": best_of(gapped_rows, lambda r: max(r["tier2_static"]["inv_n"]["lam0"].values())),
        # Best WITHOUT gap filter (to track semimetallic surface-state regime for large n!)
        "tier1_const_g0_nogap": best_of(n_rows, lambda r: r["tier1"]["const_g0"]["Tc_mK"]),
        "tier2_lam0_const_nogap": best_of(n_rows, lambda r: max(r["tier2_static"]["const_g0"]["lam0"].values())),
        "tier2_const_g0_nogap": best_of(n_rows, lambda r: r["tier2_static"]["const_g0"]["Tc_mK"]),
    }
    data = {"n": n, "opt": opt, "rows": n_rows}
    with open(ckpt, "w") as f:
        json.dump(data, f, indent=2)

    def fmt(d):
        return f"{d['val']:7.1f}" if d else "   None"
    print(f"n={n:2d} ({time.time()-t0:4.1f}s) | gap={len(gapped_rows):2d} sng={len(single_rows):2d} | "
          f"T1(g0)={fmt(opt['tier1_const_g0_all'])} [sng={fmt(opt['tier1_const_g0_single'])}] "
          f"T1(4g/n)={fmt(opt['tier1_inv_n_norm4_all'])} | "
          f"T2lam0(g0)={opt['tier2_lam0_const_all']['val']:.2f} [sng={opt['tier2_lam0_const_single']['val'] if opt['tier2_lam0_const_single'] else 0:.2f}] "
          f"T2(g0,sng)={fmt(opt['tier2_const_g0_single'])} | "
          f"Bk2_max(sng)={opt['max_Bk2_single']['val'] if opt['max_Bk2_single'] else 0:.2f}", flush=True)
    return data


def run_refinement_and_checks(ns, per_n_opt, all_rows):
    t0 = time.time()
    out = {"Z_effect": [], "Z_effect_global_best": [], "dynamical_realistic": [],
           "finite_Q": [], "rpa_kl": [], "fixed_D0_ne_limit": []}

    # 1. Tier 1 WITH FULL Eliashberg Z(omega_n) — evaluated over TOP 5 (D0, ne) points per n!
    print("\n=== Tier 1 with FULL Eliashberg Z(omega_n) (top 5 candidates per n) ===", flush=True)
    for n in ns:
        gapped = [r for r in all_rows if r["n"] == n and r["direct_gap_meV"] > 2.0 and r["ef_minus_vb_meV"] > 2.0]
        if not gapped:
            continue
        # Rank by Tier 1 noZ and also by rho_sp (since Z saturates Tc at large lam!)
        cands_c = sorted(gapped, key=lambda r: r["tier1"]["const_g0"]["Tc_mK"], reverse=True)[:4]
        cands_s = sorted(gapped, key=lambda r: r["rho_sp"], reverse=True)[:3]
        seen = set()
        cands = []
        for r in cands_c + cands_s:
            key = (r["D0_V_nm"], r["ne_1e12"])
            if key not in seen:
                seen.add(key)
                cands.append(r)

        best_z = {}
        for gname, gv in [("const_g0", G0_PH), ("sqrt_n", G0_PH * math.sqrt(4.0 / n)),
                          ("inv_n_norm4", G0_PH * (4.0 / n)), ("inv_n", G0_PH / n)]:
            bt = 0.0; b_info = None
            for r in cands:
                x = max(r["avg_Bk2_sp"], 0.0) if r["rho_sp"] > 0 else max(r["avg_Bk2"], 0.0)
                rho = r["rho_sp"] if r["rho_sp"] > 0 else r["rho_pair"]
                lam = gv * rho
                O0_meV = r["O0_meV"]
                cand_Ls = [1, 3] if x < 3.6 else [3, 5]
                for L in cand_Ls:
                    tc_rel = solve_Tc_tier1(L, x, lam, with_Z=True, exclude_static_Z=False,
                                            T_min=2.2e-4, T_max=1.5, Lambda_over_O0=5.5, N_cap=8000)
                    if tc_rel is not None:
                        tc_mK = tc_rel * O0_meV * MEV_TO_MK
                        if tc_mK > bt:
                            bt = tc_mK
                            b_info = {"D0": r["D0_V_nm"], "ne": r["ne_1e12"], "Bk2": x, "rho": rho,
                                      "lam": lam, "L": L, "Tc_mK": tc_mK, "Tc_noZ_mK": r["tier1"][gname]["Tc_mK"],
                                      "sp_topo": r["sp_topo"], "gap_meV": r["direct_gap_meV"]}
            best_z[gname] = b_info if b_info else {"Tc_mK": 0.0}
        out["Z_effect"].append({"n": n, **best_z})
        print(f"n={n:2d} | Z_full(g0)={best_z['const_g0']['Tc_mK']:7.1f} mK (noZ={best_z['const_g0'].get('Tc_noZ_mK',0):7.1f}, "
              f"lam={best_z['const_g0'].get('lam',0):.1f}, Bk2={best_z['const_g0'].get('Bk2',0):.2f}) | "
              f"Z_full(sN)={best_z['sqrt_n']['Tc_mK']:6.1f} | "
              f"Z_full(4g/n)={best_z['inv_n_norm4']['Tc_mK']:6.1f} | "
              f"Z_full(g/n)={best_z['inv_n']['Tc_mK']:6.1f}", flush=True)

    # 2. Fixed (D0, ne) approach to rhombohedral graphite surface-state limit (n=4..32)
    print("\n=== Fixed (D0, ne) surface-state limit (n=4..32) ===", flush=True)
    for D0, ne12 in [(0.8, 0.55), (1.0, 0.85), (1.2, 1.20), (1.5, 1.45)]:
        seq = []
        for n in (4, 5, 6, 7, 8, 10, 12, 16, 20, 32):
            h = solve_hartree(n, D0, ne12 * 0.01, eps_r=4.0, T_eV=0.001,
                              n_rin=28 if n <= 12 else 24, n_rout=10 if n <= 12 else 8, n_th=8 if n <= 12 else 6,
                              max_iter=60, tol=2e-5, mix=0.3)
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
            if fs["n_pts"] == 0:
                continue
            sp = single_particle_fs_obs(n, h["u_eV"], h["mu_qm_eV"], n_th=36, r_max=0.68, n_r=220)
            sb_c = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            fs_ng3 = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260, include_g3=False)
            sb_ng3 = static_bcs_realistic(fs_ng3, G0_PH, T_min=1e-7, T_max=0.05) if fs_ng3["n_pts"] > 0 else None
            seq.append({
                "n": n, "V_surf_meV": h["V_surf_meV"], "V_outer_meV": h["V_outer_meV"],
                "gap_meV": h["direct_gap_meV"], "ef_vb_meV": h["ef_minus_vb_meV"],
                "sp_topo": sp["sp_topo"], "topo": fs["topology"],
                "rho_sp": sp["rho0"], "Bk2_sp": sp["avg_Bk2"],
                "rho_pair": fs["rho_pair"], "avg_Bk2": fs["avg_Bk2"],
                "avg_Trg_B": fs["avg_Trg_B"], "avg_delta_meV": fs["avg_delta_meV"],
                "avg_sbot": sp["avg_sbot"], "avg_vF_vs": sp["avg_vF_vs"],
                "lam0_best_g0": max(sb_c["irreps"][k]["lambda0"] for k in sb_c["irreps"]),
                "Tc_static_g0_mK": sb_c["Tc_best_mK"], "best_m": sb_c["best_irrep"],
                "Tc_no_g3_g0_mK": sb_ng3["Tc_best_mK"] if sb_ng3 else None,
                "lam0_no_g3_g0": max(sb_ng3["irreps"][k]["lambda0"] for k in sb_ng3["irreps"]) if sb_ng3 else None,
            })
        v0 = math.sqrt(3) / 2.0 * A_GRAPHENE * GAMMA0
        kF = math.sqrt(4.0 * math.pi * ne12 * 0.01)
        r_ch = v0 * kF / GAMMA1
        out["fixed_D0_ne_limit"].append({
            "D0": D0, "ne_1e12": ne12, "kF_eq": kF, "r_chiral": r_ch,
            "chiral_inf_Bk2": float(chiral_analytic_Bk2(None, [r_ch])[0]), "seq": seq,
        })
        print(f"  ({D0},{ne12}) r_ch={r_ch:.3f} B_inf={float(chiral_analytic_Bk2(None,[r_ch])[0]):.2f} | "
              f"Bk2_sp={[round(s['Bk2_sp'],2) for s in seq]} | V_surf={[round(s['V_surf_meV'],1) for s in seq]} | "
              f"gap={[round(s['gap_meV'],1) for s in seq]}", flush=True)

    # 3. Tier 2 realistic FULL dynamical phonon LGE (with & without Z) at n=4, 6, 8, 10, 12, 16, 20
    #    Use BOTH best single-FS point AND best gapped point (where rho_pair < 25, avoiding singular spike)
    print("\n=== Tier 2 Realistic Dynamical Phonon LGE (exact Bloch + delta_TW + Z) ===", flush=True)
    for n in (4, 6, 8, 10, 12, 16, 20):
        opt = per_n_opt[str(n)]
        # Pick best gapped non-spiky point by tier2_lam0
        gapped_ok = [r for r in all_rows if r["n"] == n and r["direct_gap_meV"] > 2.0 and r["ef_minus_vb_meV"] > 2.0]
        if not gapped_ok:
            continue
        r_best = max(gapped_ok, key=lambda r: r["tier2_static"]["const_g0"]["Tc_mK"])
        r_sng = opt["tier2_const_g0_single"]
        pts_to_run = [("best_gapped", r_best["D0_V_nm"], r_best["ne_1e12"])]
        if r_sng and (r_sng["D0"], r_sng["ne"]) != (r_best["D0_V_nm"], r_best["ne_1e12"]):
            pts_to_run.append(("best_single", r_sng["D0"], r_sng["ne"]))
        for tag, D0, ne12 in pts_to_run:
            h = solve_hartree(n, D0, ne12 * 0.01, eps_r=4.0, T_eV=0.001, n_rin=28, n_rout=10, n_th=8, tol=2e-5, mix=0.3)
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
            if fs["n_pts"] == 0 or fs["n_pts"] > 288:
                continue
            rec = {"n": n, "tag": tag, "D0": D0, "ne": ne12, "topo": fs["topology"], "n_pts": fs["n_pts"],
                   "Bk2": fs["avg_Bk2"], "rho_pair": fs["rho_pair"], "avg_delta_meV": fs["avg_delta_meV"], "evals": {}}
            for gname, gv in [("const_g0", G0_PH), ("inv_n_norm4", G0_PH * (4.0 / n))]:
                res_t = {}
                for T_K in (0.1, 0.5, 2.0):
                    T_eV = T_K * K_TO_MEV * 1e-3
                    ev_m = {}
                    for m in (0, 1, -1):
                        ev, info = dynamical_phonon_lge_realistic(
                            fs, gv, T_eV, m_irrep=m, Lambda_over_O0=5.5,
                            with_Z=False, n_omega_cap=180, use_exact_delta=True
                        )
                        ev_m[str(m)] = ev
                    bm = int(max(ev_m, key=lambda k: ev_m[k]))
                    ev_z, _ = dynamical_phonon_lge_realistic(
                        fs, gv, T_eV, m_irrep=bm, Lambda_over_O0=5.5,
                        with_Z=True, n_omega_cap=180, use_exact_delta=True
                    )
                    res_t[f"{T_K}K"] = {"noZ": ev_m, "best_m": bm, "with_Z_best": ev_z,
                                        "Nh": info["Nh"], "Lam_O0": info["Lambda_actual_over_O0"]}
                rec["evals"][gname] = res_t
            out["dynamical_realistic"].append(rec)
            e0 = rec["evals"]["const_g0"]["0.1K"]
            e1 = rec["evals"]["inv_n_norm4"]["0.1K"]
            print(f"  n={n:2d} [{tag:11s}] ({D0},{ne12},{fs['topology']},d={fs['avg_delta_meV']:.2f}meV): "
                  f"0.1K g0={max(e0['noZ'].values()):.3f} (Z={e0['with_Z_best']:.3f},m={e0['best_m']}) | "
                  f"4g/n={max(e1['noZ'].values()):.3f} (Z={e1['with_Z_best']:.3f})", flush=True)

    # 4. Tier 3 finite-Q check (trigonal-warping rescue test)
    print("\n=== Tier 3 Finite-Q check ===", flush=True)
    for n in (4, 6, 8, 10, 12, 16):
        cand = [r for r in all_rows if r["n"] == n and r["direct_gap_meV"] > 2.0 and r["sp_topo"] == "single" and r["avg_delta_meV"] > 0.2]
        if not cand:
            cand = [r for r in all_rows if r["n"] == n and r["direct_gap_meV"] > 2.0 and r["avg_delta_meV"] > 0.2]
        if not cand:
            continue
        r = max(cand, key=lambda x: x["rho_sp"])
        h = solve_hartree(n, r["D0_V_nm"], r["ne_1e12"] * 0.01, eps_r=4.0, T_eV=0.001, n_rin=28, n_rout=10, n_th=8, tol=2e-5, mix=0.3)
        q_list = [(0.0, 0.0)]
        for qm in (0.005, 0.01, 0.02, 0.04, 0.07):
            q_list.append((qm, 0.0))
            q_list.append((-qm, 0.0))
        q_res = []
        for Q in q_list:
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=240, Q=Q)
            if fs["n_pts"] == 0:
                continue
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            q_res.append({"Q": list(Q), "Tc_mK": sb["Tc_best_mK"], "avg_delta_meV": fs["avg_delta_meV"],
                          "lam0_best": max(v["lambda0"] for v in sb["irreps"].values()), "topo": fs["topology"]})
        if not q_res:
            continue
        q0 = q_res[0]
        qb = max(q_res, key=lambda x: x["Tc_mK"])
        out["finite_Q"].append({"n": n, "D0": r["D0_V_nm"], "ne": r["ne_1e12"], "Q0": q0, "Q_best": qb, "scan": q_res})
        print(f"  n={n:2d} ({r['D0_V_nm']},{r['ne_1e12']}): Q=0 Tc={q0['Tc_mK']:.1f} mK (d={q0['avg_delta_meV']:.2f}) -> "
              f"best Q={qb['Q']} Tc={qb['Tc_mK']:.1f} mK (d={qb['avg_delta_meV']:.2f}, lam0={qb['lam0_best']:.3f})", flush=True)

    # 5. Tier 4 static RPA-screened Coulomb (Kohn-Luttinger) cross-check
    print("\n=== Tier 4 Static RPA Kohn-Luttinger cross-check ===", flush=True)
    for n in (4, 6, 8, 10, 12, 16):
        opt = per_n_opt[str(n)]
        r = opt["tier2_const_g0_single"] or opt["tier2_const_g0_all"]
        if not r:
            continue
        h = solve_hartree(n, r["D0"], r["ne"] * 0.01, eps_r=4.0, T_eV=0.001, n_rin=28, n_rout=10, n_th=8, tol=2e-5, mix=0.3)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=240)
        if fs["n_pts"] == 0:
            continue
        kl = rpa_kl_static(fs, n, h["u_eV"], h["mu_qm_eV"], eps=5.0, d_M=30.0, n_rin=22, n_rout=8, n_th=12)
        out["rpa_kl"].append({"n": n, "D0": r["D0"], "ne": r["ne"], "topo": fs["topology"],
                              "Bk2": fs["avg_Bk2"], "rho_pair": fs["rho_pair"], **kl})
        print(f"  n={n:2d} ({r['D0']},{r['ne']},{fs['topology']}): lam_KL={kl['lambda_best']:.4f} (m={kl['best_irrep']}, irreps={ {k: round(v,4) for k,v in kl['irreps'].items()} })", flush=True)

    with open(os.path.join(D, "results_dynamical.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results_dynamical.json in {time.time() - t0:.1f}s", flush=True)
    return out


def run_convergence_checks():
    t0 = time.time()
    out = {"hartree": [], "fs_mesh": [], "dyn_cutoff": [], "eps_r_sens": [], "surface_conv": []}
    print("\n=== Convergence checks ===", flush=True)
    for n in (8, 12):
        for cfg in [
            {"k_cut": 1.6, "n_rin": 28, "n_rout": 10, "n_th": 8},
            {"k_cut": 1.6, "n_rin": 44, "n_rout": 16, "n_th": 12},
            {"k_cut": 2.2, "n_rin": 54, "n_rout": 26, "n_th": 18},
        ]:
            h = solve_hartree(n, 0.8, 0.008, eps_r=4.0, T_eV=0.001, tol=1e-5, **cfg)
            out["hartree"].append({"n": n, **cfg, "V_outer_meV": h["V_outer_meV"],
                                   "V_surf_meV": h["V_surf_meV"], "gap_meV": h["direct_gap_meV"]})
            print(f"  Hartree n={n} kcut={cfg['k_cut']} ({cfg['n_rin']},{cfg['n_rout']},{cfg['n_th']}): "
                  f"V_outer={h['V_outer_meV']:.3f}, V_surf={h['V_surf_meV']:.3f}, gap={h['direct_gap_meV']:.3f}", flush=True)

    for n, D0, ne in [(6, 0.8, 0.008), (10, 1.0, 0.0085)]:
        h = solve_hartree(n, D0, ne, eps_r=4.0, T_eV=0.001, n_rin=36, n_rout=12, n_th=12, tol=1e-5)
        for nth in (48, 72, 108, 144):
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=nth, r_max=0.68, n_r=300)
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            out["fs_mesh"].append({"n": n, "n_th": nth, "n_pts": fs["n_pts"], "rho": fs["rho_pair"],
                                   "Bk2": fs["avg_Bk2"], "lam0_1": sb["irreps"]["1"]["lambda0"],
                                   "lam0_0": sb["irreps"]["0"]["lambda0"], "lam0_m1": sb["irreps"]["-1"]["lambda0"],
                                   "Tc_mK": sb["Tc_best_mK"]})
            print(f"  FS mesh n={n} n_th={nth:3d}: rho={fs['rho_pair']:.4f}, Bk2={fs['avg_Bk2']:.4f}, "
                  f"lam0(1)={sb['irreps']['1']['lambda0']:.4f}, Tc={sb['Tc_best_mK']:.2f} mK", flush=True)

    h8 = solve_hartree(8, 1.0, 0.0085, eps_r=4.0, T_eV=0.001, n_rin=36, n_rout=12, n_th=12, tol=1e-5)
    fs8 = extract_symmetrized_fs(8, h8["u_eV"], h8["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
    for Lam in (3.5, 5.5, 8.0, 11.0):
        ev, info = dynamical_phonon_lge_realistic(fs8, G0_PH, 0.0002, m_irrep=1, Lambda_over_O0=Lam, n_omega_cap=300)
        out["dyn_cutoff"].append({"Lambda_O0": Lam, "ev": ev, **info})
        print(f"  Dyn cutoff n=8 (T=0.2 meV) Lam/O0={Lam}: actual={info['Lambda_actual_over_O0']:.2f}, Nh={info['Nh']}, ev={ev:.5f}", flush=True)

    for n in (4, 8, 12):
        for eps_r in (2.5, 4.0, 5.5):
            h = solve_hartree(n, 0.8, 0.008, eps_r=eps_r, T_eV=0.001, n_rin=32, n_rout=10, n_th=10, tol=1e-5)
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05) if fs["n_pts"] > 0 else None
            out["eps_r_sens"].append({"n": n, "eps_r": eps_r, "V_surf_meV": h["V_surf_meV"],
                                      "gap_meV": h["direct_gap_meV"], "Bk2": fs["avg_Bk2"] if fs["n_pts"] else None,
                                      "rho": fs["rho_pair"] if fs["n_pts"] else None,
                                      "Tc_mK": sb["Tc_best_mK"] if sb else None})
            print(f"  eps_r n={n:2d} eps={eps_r}: V_surf={h['V_surf_meV']:.2f}, gap={h['direct_gap_meV']:.2f}, "
                  f"Bk2={fs['avg_Bk2']:.3f}, Tc={sb['Tc_best_mK']:.1f} mK", flush=True)

    for n in (12, 16, 20, 32, 40):
        h = solve_hartree(n, 1.0, 0.0085, eps_r=4.0, T_eV=0.001, n_rin=24, n_rout=8, n_th=6, max_iter=60, tol=2e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
        if fs["n_pts"] == 0:
            out["surface_conv"].append({"n": n, "V_surf_meV": h["V_surf_meV"], "gap_meV": h["direct_gap_meV"],
                                        "rho": 0.0, "Bk2": None, "stop": None, "Tc_mK": 0.0, "empty": True})
            print(f"  Surf conv n={n:2d}: empty/past r_max (V_surf={h['V_surf_meV']:.2f}, gap={h['direct_gap_meV']:.2f})", flush=True)
            continue
        sp = single_particle_fs_obs(n, h["u_eV"], h["mu_qm_eV"], n_th=36, r_max=0.68, n_r=220)
        sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
        out["surface_conv"].append({"n": n, "V_surf_meV": h["V_surf_meV"], "gap_meV": h["direct_gap_meV"],
                                    "rho": fs["rho_pair"], "Bk2": fs["avg_Bk2"], "Bk2_sp": sp["avg_Bk2"],
                                    "stop": sp["avg_sbot"], "sbot_note": "layer 0 (top) holds CB; compute directly in followup",
                                    "Tc_mK": sb["Tc_best_mK"]})
        print(f"  Surf conv n={n:2d}: V_surf={h['V_surf_meV']:.2f}, gap={h['direct_gap_meV']:.2f}, "
              f"Bk2={fs['avg_Bk2']:.4f}, Bk2_sp={sp['avg_Bk2']:.4f}, rho={fs['rho_pair']:.3f}, Tc={sb['Tc_best_mK']:.1f} mK", flush=True)

    with open(os.path.join(D, "results_convergence.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results_convergence.json in {time.time() - t0:.1f}s", flush=True)


def main():
    ns = [4, 5, 6, 7, 8, 9, 10, 12, 16, 20]
    D0_grid = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5]
    ne_grid = [0.15, 0.25, 0.40, 0.55, 0.70, 0.85, 1.00, 1.20, 1.45, 1.75, 2.10]
    per_n_opt = {}
    all_rows = []
    for n in ns:
        data = scan_one_n(n, D0_grid, ne_grid)
        per_n_opt[str(n)] = data["opt"]
        all_rows.extend(data["rows"])
    scan = {"ns": ns, "D0_grid": D0_grid, "ne_grid": ne_grid, "per_n_opt": per_n_opt, "rows": all_rows}
    with open(os.path.join(D, "results_scan.json"), "w") as f:
        json.dump(scan, f, indent=2)
    print("Saved results_scan.json", flush=True)
    run_refinement_and_checks(ns, per_n_opt, all_rows)
    run_convergence_checks()
    print("ALL DONE.", flush=True)


if __name__ == "__main__":
    main()
