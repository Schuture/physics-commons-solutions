#!/usr/bin/env python3
"""Clean damped-Hartree (NO Anderson) verification & fix for n=20, 26, 32, 40 (PC-013944).
Saves results_n20_surface_clean.json alongside this script.
"""
import json, math, os, sys, time
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
from swmc_hartree import (
    make_polar_kgrid, layer_densities_from_u, linear_u, band_observables,
    D_IL, E_OVER_EPS0, G0_PH, HBAR_VS,
)
from pairing_solver import (
    extract_symmetrized_fs, single_particle_fs_obs, static_bcs_realistic,
    dynamical_phonon_lge_realistic, solve_Tc_tier1,
)

K_TO_MEV = 1.0 / 11.60451812
MEV_TO_MK = 11604.51812


def solve_hartree_damped(n, D0, ne_nm2, eps_r=4.0, T_eV=0.001, max_iter=200, tol=2e-5, mix=0.10,
                         fold_angles=False, grid=None):
    if grid is None:
        grid = (28, 10, 8) if n <= 20 else (24, 8, 6)
    kx, ky, wk = make_polar_kgrid(0.65, grid[0], 1.6, grid[1], grid[2],
                                  c3_reduce=True, fold_angles=fold_angles)
    n0, _, _, _, _ = layer_densities_from_u(n, np.zeros(n), kx, ky, wk, 0.0, T_eV)
    n0 = 0.5 * (n0 + n0[::-1])
    u = linear_u(n, D_IL * D0 / (eps_r * (1.0 + 0.15 * n)))
    res = np.inf
    for it in range(max_iter):
        nm, mu_qm, mu_cn, cb_min, vb_max = layer_densities_from_u(n, u, kx, ky, wk, ne_nm2, T_eV)
        dn = nm - n0
        u_new = np.zeros(n)
        for l in range(n - 1):
            cd = float(np.sum(dn[l + 1:]) - np.sum(dn[:l + 1]))
            u_new[l + 1] = u_new[l] + D_IL * (-D0 + 0.5 * E_OVER_EPS0 * cd) / eps_r
        u_new -= np.mean(u_new)
        res = float(np.max(np.abs(u_new - u)))
        if res < tol:
            u = u_new
            break
        u = u + mix * (u_new - u)
        u -= np.mean(u)
    return {
        "u_eV": u, "mu_qm_eV": float(mu_qm), "gap_meV": float((cb_min - vb_max) * 1e3),
        "ef_vb_meV": float((mu_qm - vb_max) * 1e3),
        "V_top_meV": float((u[0] - u[1]) * 1e3), "V_bot_meV": float((u[-2] - u[-1]) * 1e3),
        "V_outer_meV": float((u[0] - u[-1]) * 1e3),
        "res": res, "iters": it + 1, "conv": bool(res < tol),
    }


def main():
    t0 = time.time()
    out = {"n20_clean_grid": [], "surface_limit_clean": []}

    print("=== Clean damped-Hartree n=20 grid (D0=0.8,1.0,1.2,1.5; ne=0.15..2.10) ===", flush=True)
    for D0 in (0.8, 1.0, 1.2, 1.5):
        for ne12 in (0.15, 0.40, 0.70, 0.85, 1.20, 1.45, 1.75, 2.10):
            h = solve_hartree_damped(20, D0, ne12 * 0.01, mix=0.10, max_iter=180, tol=2e-5)
            fs = extract_symmetrized_fs(20, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.78, n_r=280)
            if fs["n_pts"] == 0:
                continue
            sp = single_particle_fs_obs(20, h["u_eV"], h["mu_qm_eV"], n_th=36, r_max=0.78, n_r=240)
            sb_g0 = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            sb_4n = static_bcs_realistic(fs, G0_PH * (4.0 / 20.0), T_min=1e-7, T_max=0.05)
            l0_g0 = max(v["lambda0"] for v in sb_g0["irreps"].values())
            l0_4n = max(v["lambda0"] for v in sb_4n["irreps"].values())
            rec = {
                "n": 20, "D0": D0, "ne": ne12, "V_top_meV": h["V_top_meV"], "V_outer_meV": h["V_outer_meV"],
                "gap_meV": h["gap_meV"], "ef_vb_meV": h["ef_vb_meV"], "conv": h["conv"], "res": h["res"],
                "topo": fs["topology"], "sp_topo": sp["sp_topo"],
                "rho_pair": fs["rho_pair"], "rho_sp": sp["rho0"],
                "Bk2_pair": fs["avg_Bk2"], "Bk2_sp": sp["avg_Bk2"],
                "delta_meV": fs["avg_delta_meV"],
                "lam0_g0": l0_g0, "best_m_g0": sb_g0["best_irrep"], "Tc_static_g0_mK": sb_g0["Tc_best_mK"],
                "lam0_4g_n": l0_4n, "Tc_static_4g_n_mK": sb_4n["Tc_best_mK"],
            }
            out["n20_clean_grid"].append(rec)
            if l0_g0 > 0.15 or sb_g0["Tc_best_mK"] > 0:
                print(f"  n=20 ({D0},{ne12:4.2f}) Vtop={h['V_top_meV']:4.1f} gap={h['gap_meV']:5.1f} {fs['topology']:12s} "
                      f"Bk2_sp={sp['avg_Bk2']:5.2f} rho_p={fs['rho_pair']:4.2f} d={fs['avg_delta_meV']:4.2f} | "
                      f"lam0(g0)={l0_g0:.3f} (m={sb_g0['best_irrep']}) Tc={sb_g0['Tc_best_mK']:6.1f} mK | 4g/n lam0={l0_4n:.3f}", flush=True)

    # Best n=20 row summary
    g20 = [r for r in out["n20_clean_grid"] if r["conv"] and r["gap_meV"] > 2.0 and r["ef_vb_meV"] > 2.0]
    if g20:
        b = max(g20, key=lambda r: r["lam0_g0"])
        bt = max(g20, key=lambda r: r["Tc_static_g0_mK"])
        print(f"  => n=20 BEST lam0(g0): {b['lam0_g0']:.3f} at ({b['D0']},{b['ne']},{b['topo']},Tc={b['Tc_static_g0_mK']:.1f} mK) | BEST Tc: {bt['Tc_static_g0_mK']:.1f} mK at ({bt['D0']},{bt['ne']})", flush=True)
        # Run dynamical+Z at 0.1K on best n=20 point!
        h_b = solve_hartree_damped(20, b["D0"], b["ne"] * 0.01, mix=0.10, max_iter=180, tol=2e-5)
        fs_b = extract_symmetrized_fs(20, h_b["u_eV"], h_b["mu_qm_eV"], n_th=72, r_max=0.78, n_r=280)
        if fs_b["n_pts"] > 0 and fs_b["n_pts"] <= 288:
            ev_g0, info = dynamical_phonon_lge_realistic(fs_b, G0_PH, 0.1 * K_TO_MEV * 1e-3, m_irrep=1, Lambda_over_O0=5.5, with_Z=True, n_omega_cap=220)
            ev_4n, _ = dynamical_phonon_lge_realistic(fs_b, G0_PH * (4.0 / 20.0), 0.1 * K_TO_MEV * 1e-3, m_irrep=1, Lambda_over_O0=5.5, with_Z=True, n_omega_cap=220)
            b["dyn_Z_0p1K_g0"] = ev_g0
            b["dyn_Z_0p1K_4g_n"] = ev_4n
            print(f"  => n=20 BEST dyn+Z @0.1K (m=1): g0={ev_g0:.3f}, 4g/n={ev_4n:.3f} (Nh={info['Nh']})", flush=True)

    print("\n=== Clean damped-Hartree surface-limit sequence n=8,12,16,20,26,32,40 ===", flush=True)
    for D0, ne12 in [(1.0, 0.85), (1.0, 2.10)]:
        seq = []
        for n in (8, 12, 16, 20, 26, 32, 40):
            h = solve_hartree_damped(n, D0, ne12 * 0.01, mix=0.10 if n <= 20 else 0.06, max_iter=200, tol=2e-5)
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.78, n_r=280)
            sp = single_particle_fs_obs(n, h["u_eV"], h["mu_qm_eV"], n_th=36, r_max=0.78, n_r=240)
            sb_g0 = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05) if fs["n_pts"] else None
            sb_4n = static_bcs_realistic(fs, G0_PH * (4.0 / n), T_min=1e-7, T_max=0.05) if fs["n_pts"] else None
            mu_z_g0 = mu_z_4n = None
            if fs["n_pts"] > 0 and fs["n_pts"] <= 288 and h["gap_meV"] > 2.0:
                mu_z_g0, _ = dynamical_phonon_lge_realistic(fs, G0_PH, 0.1 * K_TO_MEV * 1e-3, m_irrep=1, Lambda_over_O0=5.5, with_Z=True, n_omega_cap=180)
                mu_z_4n, _ = dynamical_phonon_lge_realistic(fs, G0_PH * (4.0 / n), 0.1 * K_TO_MEV * 1e-3, m_irrep=1, Lambda_over_O0=5.5, with_Z=True, n_omega_cap=180)
            rec = {
                "n": n, "D0": D0, "ne": ne12, "V_top_meV": h["V_top_meV"], "V_bot_meV": h["V_bot_meV"],
                "gap_meV": h["gap_meV"], "ef_vb_meV": h["ef_vb_meV"], "conv": h["conv"], "res": h["res"],
                "sp_r_min": sp.get("min_r"), "sp_r_max": sp.get("max_r"),
                "rho_sp": sp["rho0"], "Bk2_sp": sp["avg_Bk2"],
                "rho_pair": fs["rho_pair"], "Bk2_pair": fs["avg_Bk2"] if fs["n_pts"] else None,
                "lam0_g0": max(v["lambda0"] for v in sb_g0["irreps"].values()) if sb_g0 else 0.0,
                "Tc_static_g0_mK": sb_g0["Tc_best_mK"] if sb_g0 else 0.0,
                "lam0_4g_n": max(v["lambda0"] for v in sb_4n["irreps"].values()) if sb_4n else 0.0,
                "mu_Z_0p1K_g0": mu_z_g0, "mu_Z_0p1K_4g_n": mu_z_4n,
            }
            seq.append(rec)
            print(f"  ({D0},{ne12}) n={n:2d}: conv={h['conv']} Vtop={h['V_top_meV']:4.1f} gap={h['gap_meV']:5.1f} "
                  f"r={sp.get('min_r',0):.3f}..{sp.get('max_r',0):.3f} Bk2_sp={sp['avg_Bk2']:6.2f} "
                  f"lam0(g0)={rec['lam0_g0']:.3f} Tc={rec['Tc_static_g0_mK']:6.1f} mK "
                  f"muZ_0.1K={f'{mu_z_g0:.3f}' if mu_z_g0 else 'N/A'} | 4g/n lam0={rec['lam0_4g_n']:.3f} "
                  f"muZ={f'{mu_z_4n:.3f}' if mu_z_4n else 'N/A'}", flush=True)
        out["surface_limit_clean"].append({"D0": D0, "ne": ne12, "seq": seq})

    with open(os.path.join(D, "results_n20_surface_clean.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results_n20_surface_clean.json in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
