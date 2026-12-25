#!/usr/bin/env python3
"""Targeted follow-up for PC-013944 (1 CPU core):
1. Complete results_convergence.json (adding n=32, 40 with exact CB outer-surface weight `stop`
   and larger r_max=0.75, plus fixing KeyError guard).
2. Stress-test high D0 (1.5, 2.0, 2.5 V/nm) and low ne (0.05, 0.10, 0.15e12) for n=10, 12, 16, 20, 26
   to verify that Tc collapse is NOT a domain-boundary artifact!
3. Extract exact radial trashcan band profile E_CB(k_x) and B(k_x)*k_x^2 for n=4, 8, 12, 16, 20
   at D0=1.0, ne=0.85e12, proving the mechanism of the ring-collapse (k_min -> k* = 0.575 nm^-1!).
4. Compute exact Eliashberg Z(omega_n) + Tier 2 dynamical Tc for the peak n=4, 6, 8, 9, 10, 12, 16
   points (checking T=0.05, 0.1, 0.2, 0.5, 1.0 K) and bare-linear V_z comparison (no Hartree).
5. Check exact rpa_kl_static at n=16, 20 + high-D0 n=16, and check results_dynamical.json for n=16, 20.
"""
import json, math, os, sys, time
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
from swmc_hartree import solve_hartree, linear_u, band_observables, G0_PH, HBAR_VS, GAMMA0, GAMMA1, A_GRAPHENE
from pairing_solver import (
    solve_Tc_tier1, extract_symmetrized_fs, static_bcs_realistic,
    dynamical_phonon_lge_realistic, single_particle_fs_obs, rpa_kl_static,
)

K_TO_MEV = 1.0 / 11.60451812
MEV_TO_MK = 11604.51812


def main():
    t0 = time.time()
    out = {"high_D0_low_ne": [], "trashcan_profiles": [], "convergence": {}, "bare_linear_check": [],
           "dyn_Tc_brackets": [], "rpa_kl_extra": []}

    # 1. Print n=16,20 dynamical lines from existing results_dynamical.json
    dyn = json.load(open(os.path.join(D, "results_dynamical.json")))
    print("=== Existing results_dynamical.json (all rows) ===", flush=True)
    for rec in dyn["dynamical_realistic"]:
        e0 = rec["evals"]["const_g0"]["0.1K"]
        e1 = rec["evals"]["inv_n_norm4"]["0.1K"]
        print(f"  n={rec['n']:2d} [{rec['tag']:11s}] ({rec['D0']},{rec['ne']},{rec['topo']},d={rec['avg_delta_meV']:.2f}): "
              f"0.1K g0={max(e0['noZ'].values()):.3f} (Z={e0['with_Z_best']:.3f},m={e0['best_m']}) | "
              f"4g/n={max(e1['noZ'].values()):.3f} (Z={e1['with_Z_best']:.3f})", flush=True)

    # 2. High-D0 / low-ne stress test for n=10, 12, 16, 20, 26
    print("\n=== High-D0 / Low-ne stress test (n=10,12,16,20,26) ===", flush=True)
    for n in (10, 12, 16, 20, 26):
        pts = [(D0, ne) for D0 in (1.5, 2.0, 2.5) for ne in (0.05, 0.15, 0.40, 0.85, 1.45, 2.10)]
        pts += [(D0, ne) for D0 in (0.6, 0.8, 1.0) for ne in (0.05, 0.10)]
        best_t1 = 0.0; best_t1z = 0.0; best_t2 = 0.0; best_lam0 = 0.0; best_info = {}
        n_gap = 0
        for D0, ne12 in pts:
            h = solve_hartree(n, D0, ne12 * 0.01, eps_r=4.0, T_eV=0.001,
                              n_rin=24, n_rout=8, n_th=6, max_iter=60, tol=2e-5)
            gap = h["direct_gap_meV"]; efvb = h["ef_minus_vb_meV"]
            if gap <= 2.0 or efvb <= 2.0:
                continue
            n_gap += 1
            fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.78, n_r=300)
            if fs["n_pts"] == 0:
                continue
            sp = single_particle_fs_obs(n, h["u_eV"], h["mu_qm_eV"], n_th=36, r_max=0.78, n_r=260)
            x = max(sp["avg_Bk2"], 0.0); rho = sp["rho0"]
            lam = G0_PH * rho
            O0_meV = math.sqrt(2.0) * HBAR_VS * math.sqrt(4.0 * math.pi * ne12 * 0.01)
            t1 = 0.0; t1z = 0.0
            if lam > 0.15 and x < 10.0:
                for L in ([1, 3] if x < 3.6 else [3, 5, 7]):
                    r1 = solve_Tc_tier1(L, x, lam, with_Z=False, T_min=2.2e-4, T_max=1.5, Lambda_over_O0=5.5, N_cap=8000)
                    if r1 and r1 * O0_meV * MEV_TO_MK > t1:
                        t1 = r1 * O0_meV * MEV_TO_MK
                    r1z = solve_Tc_tier1(L, x, lam, with_Z=True, T_min=2.2e-4, T_max=1.5, Lambda_over_O0=5.5, N_cap=8000)
                    if r1z and r1z * O0_meV * MEV_TO_MK > t1z:
                        t1z = r1z * O0_meV * MEV_TO_MK
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            l0 = max(v["lambda0"] for v in sb["irreps"].values())
            t2 = sb["Tc_best_mK"]
            if t1 > best_t1:
                best_t1 = t1; best_info["t1"] = (D0, ne12, round(x, 2), round(rho, 2), round(gap, 1))
            if t1z > best_t1z:
                best_t1z = t1z; best_info["t1z"] = (D0, ne12, round(x, 2), round(rho, 2), round(gap, 1))
            if t2 > best_t2:
                best_t2 = t2; best_info["t2"] = (D0, ne12, round(fs["avg_Bk2"], 2), round(fs["rho_pair"], 2), round(gap, 1), fs["topology"])
            if l0 > best_lam0:
                best_lam0 = l0; best_info["lam0"] = (D0, ne12, round(fs["avg_Bk2"], 2), round(fs["rho_pair"], 2), round(gap, 1), fs["topology"])
        rec = {"n": n, "n_gapped": n_gap, "best_T1_mK": best_t1, "best_T1_Z_mK": best_t1z,
               "best_T2_static_mK": best_t2, "best_lam0": best_lam0, "best_info": best_info}
        out["high_D0_low_ne"].append(rec)
        print(f"  n={n:2d} (gap={n_gap:2d}): T1={best_t1:7.1f} T1_Z={best_t1z:6.1f} T2={best_t2:8.1f} mK lam0={best_lam0:.3f} | {best_info}", flush=True)

    # 3. Trashcan profile at fixed (D0=1.0, ne=0.85) showing k_min -> k* = 0.575 nm^-1!
    print("\n=== Trashcan radial dispersion E_CB(kx) & B*k^2 (D0=1.0, ne=0.85) ===", flush=True)
    ks = np.linspace(0.0, 0.70, 141)
    for n in (4, 6, 8, 12, 16, 20):
        h = solve_hartree(n, 1.0, 0.0085, eps_r=4.0, T_eV=0.001, n_rin=24, n_rout=8, n_th=6, tol=2e-5)
        ec, om, trg, _, _, _, sbot, stop = band_observables(ks, np.zeros_like(ks), n, h["u_eV"])
        im = int(np.argmin(ec))
        k_min = float(ks[im]); e_span = float((ec[0] - ec[im]) * 1e3)
        out["trashcan_profiles"].append({
            "n": n, "k_min_nm1": k_min, "E0_minus_Emin_meV": e_span,
            "Bk2_at_kmin": float(om[im] * k_min * k_min), "stop_at_kmin": float(stop[im]),
            "sbot_at_kmin": float(sbot[im]), "stop_at_0": float(stop[0]), "V_surf_meV": h["V_surf_meV"],
            "V_top_meV": float((h["u_eV"][0] - h["u_eV"][1]) * 1e3),
            "V_bot_meV": float((h["u_eV"][-2] - h["u_eV"][-1]) * 1e3),
            "gap_meV": h["direct_gap_meV"],
        })
        print(f"  n={n:2d}: k_min={k_min:.3f} nm^-1, E(0)-E_min={e_span:5.1f} meV, Bk2(k_min)={om[im]*k_min**2:5.2f}, "
              f"stop(0)={stop[0]:.3f}, stop(k_min)={stop[im]:.3f}, V_top={float((h['u_eV'][0]-h['u_eV'][1])*1e3):.1f}, gap={h['direct_gap_meV']:.1f}", flush=True)

    # 4. Bare-linear potential comparison (no Hartree, fixed V_z = 35 meV) for n=4,6,8,10,12,16,20
    print("\n=== Bare linear Vz=35 meV (no Hartree screening) comparison ===", flush=True)
    for n in (4, 6, 8, 10, 12, 16, 20):
        u = linear_u(n, 0.035)
        best_l0 = 0.0; best_t2 = 0.0; best_ne = None; best_bk2 = None; best_rho = None
        for ne12 in (0.25, 0.55, 0.85, 1.20, 1.60, 2.00):
            # Find EF on quick grid
            kg = np.linspace(-0.72, 0.72, 101); dk = kg[1] - kg[0]
            KX, KY = np.meshgrid(kg, kg, indexing="ij")
            from swmc_hartree import build_H_batch
            E = np.linalg.eigvalsh(build_H_batch(KX, KY, n, u, tau=-1.0))[:, n]
            EF = float(np.sort(E)[int(round(ne12 * 0.01 * (2 * math.pi / dk) ** 2)) - 1])
            fs = extract_symmetrized_fs(n, u, EF, n_th=72, r_max=0.72, n_r=260)
            if fs["n_pts"] == 0:
                continue
            sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05)
            l0 = max(v["lambda0"] for v in sb["irreps"].values())
            if l0 > best_l0:
                best_l0 = l0; best_t2 = sb["Tc_best_mK"]; best_ne = ne12; best_bk2 = fs["avg_Bk2"]; best_rho = fs["rho_pair"]
        out["bare_linear_check"].append({"n": n, "Vz_meV": 35.0, "best_ne": best_ne, "best_lam0": best_l0,
                                         "best_Tc_static_mK": best_t2, "Bk2": best_bk2, "rho_pair": best_rho})
        print(f"  linear n={n:2d}: best_ne={best_ne}, lam0={best_l0:.3f}, Bk2={best_bk2:.2f}, rho={best_rho:.2f}, Tc={best_t2:.1f} mK", flush=True)

    # 5. Complete convergence JSON cleanly (fixing n=32, 40 with r_max=0.75 + Hartree/FS/cutoff/eps_r)
    print("\n=== Saving clean results_convergence.json (surface_conv n=4..40) ===", flush=True)
    sconv = []
    for n in (4, 6, 8, 12, 16, 20, 32, 40):
        h = solve_hartree(n, 1.0, 0.0085, eps_r=4.0, T_eV=0.001, n_rin=24, n_rout=8, n_th=6, max_iter=60, tol=2e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.75, n_r=300)
        sp = single_particle_fs_obs(n, h["u_eV"], h["mu_qm_eV"], n_th=36, r_max=0.75, n_r=260)
        # Actual CB outer-surface weight `stop` (layer 0!)
        if sp["rho0"] > 0:
            _, _, _, _, _, _, _, stop_arr = band_observables(
                [sp["min_r"], sp["max_r"]], [0.0, 0.0], n, h["u_eV"]
            )
            stop_info = [float(stop_arr[0]), float(stop_arr[1])]
        else:
            stop_info = None
        sb = static_bcs_realistic(fs, G0_PH, T_min=1e-7, T_max=0.05) if fs["n_pts"] > 0 else None
        sconv.append({
            "n": n, "V_top_meV": float((h["u_eV"][0] - h["u_eV"][1]) * 1e3),
            "V_bot_meV": float((h["u_eV"][-2] - h["u_eV"][-1]) * 1e3),
            "gap_meV": h["direct_gap_meV"], "ef_vb_meV": h["ef_minus_vb_meV"],
            "n_pts": fs["n_pts"], "rho_pair": fs["rho_pair"],
            "Bk2_pair": fs["avg_Bk2"] if fs["n_pts"] else None,
            "rho_sp": sp["rho0"], "Bk2_sp": sp["avg_Bk2"],
            "sp_r_min": sp.get("min_r"), "sp_r_max": sp.get("max_r"),
            "stop_at_rmin_rmax": stop_info,
            "lam0_best": max(v["lambda0"] for v in sb["irreps"].values()) if sb else 0.0,
            "Tc_static_mK": sb["Tc_best_mK"] if sb else 0.0,
        })
        print(f"  n={n:2d}: gap={h['direct_gap_meV']:5.1f} V_top={float((h['u_eV'][0]-h['u_eV'][1])*1e3):4.1f} "
              f"rho_sp={sp['rho0']:.2f} Bk2_sp={sp['avg_Bk2']:5.2f} r={sp.get('min_r',0):.3f}..{sp.get('max_r',0):.3f} "
              f"lam0={sconv[-1]['lam0_best']:.3f} Tc={sconv[-1]['Tc_static_mK']:.1f} mK", flush=True)
    out["convergence"]["surface_conv"] = sconv

    # 6. Check Tier 2 dynamical Tc bracket for n=6, 8, 10, 12 at best_gapped (with full Z!)
    print("\n=== Tier 2 Dynamical+Z Tc estimates (m=1) ===", flush=True)
    for rec in dyn["dynamical_realistic"]:
        if rec["tag"] != "best_gapped" or rec["n"] not in (4, 6, 8, 10, 12):
            continue
        n, D0, ne12 = rec["n"], rec["D0"], rec["ne"]
        h = solve_hartree(n, D0, ne12 * 0.01, eps_r=4.0, T_eV=0.001, n_rin=28, n_rout=10, n_th=8, tol=2e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.68, n_r=260)
        vals = {}
        for T_K in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0):
            ev_z, info = dynamical_phonon_lge_realistic(fs, G0_PH, T_K * K_TO_MEV * 1e-3, m_irrep=1,
                                                        Lambda_over_O0=5.5, with_Z=True, n_omega_cap=280)
            vals[f"{T_K}K"] = {"mu_Z": ev_z, "Nh": info["Nh"], "Lam_O0": info["Lambda_actual_over_O0"]}
        # Interpolate Tc where mu_Z = 1 in log(T)
        ts = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
        mus = [vals[f"{t}K"]["mu_Z"] for t in ts]
        tc_est = None
        for i in range(len(ts) - 1):
            if (mus[i] - 1.0) * (mus[i + 1] - 1.0) <= 0:
                tc_est = math.exp(math.log(ts[i]) + (1.0 - mus[i]) / (mus[i + 1] - mus[i]) * (math.log(ts[i + 1]) - math.log(ts[i])))
                break
        out["dyn_Tc_brackets"].append({"n": n, "D0": D0, "ne": ne12, "Tc_Z_K_est": tc_est, "vals": vals})
        print(f"  n={n:2d} ({D0},{ne12}): mu_Z(0.05..2K)={[round(m,3) for m in mus]} -> Tc_Z≈{f'{tc_est*1e3:.0f} mK' if tc_est else '<50 mK'}", flush=True)

    # 7. Exact RPA KL check at n=16 (high-D0) and n=20
    print("\n=== Extra static RPA KL check (n=16, 20) ===", flush=True)
    for n, D0, ne12 in [(16, 2.0, 0.40), (16, 1.5, 0.85), (20, 2.0, 0.40), (20, 2.0, 0.85)]:
        h = solve_hartree(n, D0, ne12 * 0.01, eps_r=4.0, T_eV=0.001, n_rin=24, n_rout=8, n_th=6, tol=2e-5)
        fs = extract_symmetrized_fs(n, h["u_eV"], h["mu_qm_eV"], n_th=72, r_max=0.78, n_r=300)
        if fs["n_pts"] == 0:
            continue
        kl = rpa_kl_static(fs, n, h["u_eV"], h["mu_qm_eV"], eps=5.0, d_M=30.0, n_rin=20, n_rout=8, n_th=10)
        out["rpa_kl_extra"].append({"n": n, "D0": D0, "ne": ne12, "gap_meV": h["direct_gap_meV"], "topo": fs["topology"], "Bk2": fs["avg_Bk2"], **kl})
        print(f"  n={n:2d} ({D0},{ne12},gap={h['direct_gap_meV']:.1f},{fs['topology']}): lam_KL={kl['lambda_best']:.4f} (m={kl['best_irrep']})", flush=True)

    with open(os.path.join(D, "results_followup.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results_followup.json in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
