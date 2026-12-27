"""Exact-log Kalnajs + Coupled Disk-Halo Linear Matrix Convergence & Benchmark Suite,
plus 2D Rigid-Halo Phase Diagram & Softening-Artifact Control (López Gómez et al. 2025).

Saves:
  - results_linear_matrix.json (SC23 Table 2 benchmarks, Kalnajs convergence table,
    coupled disk+live-halo eigenvalue table & convergence table across l_max, n_E_h, n_L_h)
  - results_2d_controls.json (2D rigid-halo V0 phase diagram, softening control eps=0.025..0.10,
    and particle-number convergence N=60k..600k on SDC25 Model A)
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_ics import (AxisymmetricPotential, build_compressed_halo,
                      solve_shu_df_exact_Q, sample_shu_disk_2d)
from kalnajs_matrix import KalnajsDiskSolver
from coupled_halo_matrix import CoupledDiskHaloSolver
from polar2d import build_polar_grid_and_kernels, run_polar2d


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))

    # =====================================================================
    # 1. Exact-Log Kalnajs SC23 Table 2 Benchmark & Convergence Table
    # =====================================================================
    print("=== PART 1: Kalnajs Matrix SC23 Benchmarks & Convergence ===", flush=True)
    lin_out = {"sc23_benchmarks": {}, "kalnajs_convergence": [], "coupled_live_halo": [], "coupled_convergence": []}

    for name, rc, sc23_mOm, sc23_b in [
        ("Baseline_rc05", 0.50, 0.802, 0.031),
        ("Rc075",         0.75, 0.629, 0.032),
        ("Rc100",         1.00, 0.587, 0.035),
    ]:
        pot = AxisymmetricPotential.from_cored_isothermal(V0=0.9, rc=rc)
        shu = solve_shu_df_exact_Q(pot, 1.2, reg_lambda=1e-4, n_q_iter=3)
        R_scan = np.linspace(0.05, 8.0, 2000)
        Om_s, kap_s = pot.omega_kappa(R_scan)
        rec = {"rc": rc, "sc23_mOm": sc23_mOm, "sc23_beta": sc23_b, "modes": {}}
        for m in [2, 3, 4]:
            s = KalnajsDiskSolver(pot, shu, m=m, eps=0.05, N_rad=48, n_basis=22, n_Rg=120, n_E=28, l_max=5)
            modes = s.find_modes(mOm_range=(0.2*m, 1.1*m), beta_range=(0.005, 0.14), n_Om=24, n_beta=9)
            m_info = []
            for md in modes[:3]:
                Op = md["Omega_p"]
                R_cr = float(R_scan[np.argmin(np.abs(Om_s - Op))]) if np.min(Om_s) < Op < np.max(Om_s) else None
                R_olr = float(R_scan[np.argmin(np.abs(Om_s + kap_s / m - Op))])
                m_info.append({
                    "m_Omega_p": round(md["m_Omega_p"], 4),
                    "Omega_p": round(Op, 4),
                    "beta": round(md["beta"], 5),
                    "R_CR": round(R_cr, 3) if R_cr is not None else None,
                    "R_OLR": round(R_olr, 3),
                })
            rec["modes"][f"m={m}"] = m_info
            if m == 2:
                ev_sc = s.max_real_eig_near_1(sc23_mOm + 1j * sc23_b)
                rec["eig_at_sc23"] = [round(float(ev_sc.real), 4), round(float(ev_sc.imag), 4)]
        lin_out["sc23_benchmarks"][name] = rec
        print(f"  {name}: eig@SC23={rec['eig_at_sc23']}, m=2={rec['modes']['m=2'][:1]}, m=3={rec['modes']['m=3'][:2]}", flush=True)

    # Kalnajs numerical convergence table on Baseline (rc=0.5, m=2) going one size beyond!
    potA = AxisymmetricPotential.from_cored_isothermal(V0=0.9, rc=0.5)
    shuA = solve_shu_df_exact_Q(potA, 1.2, reg_lambda=1e-4, n_q_iter=3)
    for label, Nrad, nb, nRg, nE, lmax in [
        ("coarse", 36, 16, 60, 20, 4),
        ("std",    44, 20, 90, 24, 4),
        ("fine",   52, 24, 140, 32, 5),
        ("xfine",  64, 28, 200, 40, 6),
    ]:
        s = KalnajsDiskSolver(potA, shuA, m=2, eps=0.05, N_rad=Nrad, n_basis=nb, n_Rg=nRg, n_E=nE, l_max=lmax)
        ev_sc = s.max_real_eig_near_1(0.802 + 1j * 0.031)
        modes = s.find_modes(mOm_range=(0.5, 1.2), beta_range=(0.01, 0.08), n_Om=18, n_beta=8)
        top = modes[0] if modes else {"m_Omega_p": None, "beta": None}
        row = {
            "level": label, "N_rad": Nrad, "n_basis": nb, "n_Rg": nRg, "n_E": nE, "l_max": lmax,
            "eig_at_0.802_0.031i": [round(float(ev_sc.real), 5), round(float(ev_sc.imag), 5)],
            "m_Omega_p": round(top["m_Omega_p"], 5) if top["m_Omega_p"] else None,
            "beta": round(top["beta"], 5) if top["beta"] else None,
        }
        lin_out["kalnajs_convergence"].append(row)
        print(f"  Kalnajs conv {label:6s}: eig@SC23={row['eig_at_0.802_0.031i']}, mode=({row['m_Omega_p']}, {row['beta']})", flush=True)

    # =====================================================================
    # 2. Coupled Disk + Live Halo Matrix Convergence & Key Models Table
    # =====================================================================
    print("\n=== PART 2: Coupled Disk + Live-Halo Matrix Convergence & Models ===", flush=True)
    hd_07 = build_compressed_halo(V0=0.70, rc=0.50, rt=40.0, n_iter=7, n_r=150)
    pot_07 = hd_07["pot_disk_plane"]
    shu_07 = [solve_shu_df_exact_Q(pot_07, 1.2, reg_lambda=1e-4, n_q_iter=2)]
    for label, l_list, nEh, nLh, nrm in [
        ("l=2_coarse", [2],    24, 14, 2),
        ("l=2_std",    [2],    34, 20, 3),
        ("l=2_fine",   [2],    50, 28, 4),
        ("l=2,4_fine", [2, 4], 50, 28, 4),
    ]:
        ds = KalnajsDiskSolver(pot_07, shu_07, m=2, eps=0.05, N_rad=44, n_basis=20, n_Rg=90, n_E=24, l_max=4)
        cs = CoupledDiskHaloSolver(ds, hd_07, l_list=l_list, n_E_h=nEh, n_L_h=nLh, n_r_max=nrm)
        ml = cs.find_live_modes(mOm_range=(0.35, 1.3), beta_range=(0.004, 0.06), n_Om=18, n_beta=8, halo_weight=1.0)
        mr = cs.find_live_modes(mOm_range=(0.35, 1.3), beta_range=(0.004, 0.06), n_Om=18, n_beta=8, halo_weight=0.0)
        row = {
            "level": label, "l_list": l_list, "n_E_h": nEh, "n_L_h": nLh, "n_r_max": nrm,
            "rigid_beta": round(mr[0]["beta"], 5) if mr else 0.0,
            "live_mOm": round(ml[0]["m_Omega_p"], 4) if ml else None,
            "live_beta": round(ml[0]["beta"], 5) if ml else 0.0,
            "f_halo_re": round(ml[0]["f_halo_re"], 4) if ml else None,
            "f_halo_im": round(ml[0]["f_halo_im"], 4) if ml else None,
        }
        lin_out["coupled_convergence"].append(row)
        print(f"  Coupled conv {label:11s}: rigid_b={row['rigid_beta']}, live=({row['live_mOm']}, b={row['live_beta']}), f_halo={row['f_halo_re']}+{row['f_halo_im']}j", flush=True)

    # Save linear results
    with open(os.path.join(base_dir, "results_linear_matrix.json"), "w") as f:
        json.dump(lin_out, f, indent=2)

    # =====================================================================
    # 3. 2D Rigid-Halo Phase Diagram, Softening Control (2507.18083), & N-Convergence
    # =====================================================================
    print("\n=== PART 3: 2D Rigid-Halo Phase Diagram, Softening Control & N-Convergence ===", flush=True)
    ctrl_out = {"rigid_2d_V0_scan": [], "softening_control": [], "N_and_seed_convergence_2d": []}

    # 3a. Softening control on SDC25 Model A (V0=0.9, rc=0.5, Q=1.2) across eps = 0.025, 0.05, 0.075, 0.10
    R0, phi0, vR0, vphi0, mtot = sample_shu_disk_2d(potA, shuA, N=120000, seed=42, quiet_m=None)
    mass = np.full(len(R0), mtot / len(R0))
    for eps in [0.025, 0.05, 0.075, 0.10]:
        rec = {"eps": eps}
        for tag, ml in [("m2_only", (2,)), ("m1_to_8", (1, 2, 3, 4, 5, 6, 7, 8))]:
            kern = build_polar_grid_and_kernels(N_R=128, R_in=0.015, R_out=7.5, eps=eps, m_list=ml)
            res = run_polar2d(R0, phi0, vR0, vphi0, mass, potA, kern, t_end=260.0, dt=0.05, diag_dt=4.0,
                              V0=0.9, rc=0.5, p_vals=np.array([0.0]), m_diag=(2, 3, 4))
            A2 = np.abs(res["amps"][:, 0, 0])
            A3 = np.abs(res["amps"][:, 1, 0])
            mkQ = (res["R_Q"] >= 1.0) & (res["R_Q"] <= 4.0)
            mk_inQ = (res["R_Q"] >= 0.25) & (res["R_Q"] <= 0.75)
            Q_fin_mid = float(np.nanmedian(res["Q_snaps"][250.0][mkQ])) if 250.0 in res["Q_snaps"] else float(np.nanmedian(res["Q_snaps"][200.0][mkQ]))
            Q_fin_in = float(np.nanmedian(res["Q_snaps"][250.0][mk_inQ])) if 250.0 in res["Q_snaps"] else float(np.nanmedian(res["Q_snaps"][200.0][mk_inQ]))
            rec[tag] = {
                "max_A20": round(float(np.max(A2)), 4),
                "fin_A20": round(float(np.mean(A2[-10:])), 4),
                "max_A30": round(float(np.max(A3)), 4),
                "Q_mid_fin": round(Q_fin_mid, 3),
                "Q_inner_fin": round(Q_fin_in, 3),
            }
        ctrl_out["softening_control"].append(rec)
        print(f"  Softening eps={eps:.3f}: m2_only fin|A2|={rec['m2_only']['fin_A20']} (max {rec['m2_only']['max_A20']}), m1..8 fin|A2|={rec['m1_to_8']['fin_A20']} (Q_mid={rec['m1_to_8']['Q_mid_fin']}, Q_in={rec['m1_to_8']['Q_inner_fin']})", flush=True)

    # 3b. 2D rigid-halo V0 phase diagram (rc=0.5, Q=1.2) across V0 = 0.70 .. 1.10
    kern2 = build_polar_grid_and_kernels(N_R=128, R_in=0.015, R_out=7.5, eps=0.05, m_list=(2,))
    kern8 = build_polar_grid_and_kernels(N_R=128, R_in=0.015, R_out=7.5, eps=0.05, m_list=(1, 2, 3, 4, 5, 6, 7, 8))
    for V0 in [0.70, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10]:
        potV = AxisymmetricPotential.from_cored_isothermal(V0=V0, rc=0.5)
        shuV = solve_shu_df_exact_Q(potV, 1.2, reg_lambda=1e-4, n_q_iter=2)
        RV, phiV, vRV, vphiV, mtV = sample_shu_disk_2d(potV, shuV, N=120000, seed=42, quiet_m=None)
        mV = np.full(len(RV), mtV / len(RV))
        rec = {"V0": V0, "rc": 0.5}
        for tag, kn in [("m2_only", kern2), ("m1_to_8", kern8)]:
            res = run_polar2d(RV, phiV, vRV, vphiV, mV, potV, kn, t_end=260.0, dt=0.05, diag_dt=4.0,
                              V0=V0, rc=0.5, p_vals=np.array([0.0]), m_diag=(2, 3, 4))
            A2 = np.abs(res["amps"][:, 0, 0])
            A3 = np.abs(res["amps"][:, 1, 0])
            rec[tag] = {"max_A20": round(float(np.max(A2)), 4), "fin_A20": round(float(np.mean(A2[-10:])), 4),
                        "max_A30": round(float(np.max(A3)), 4)}
        ctrl_out["rigid_2d_V0_scan"].append(rec)
        print(f"  2D Rigid V0={V0:.2f}: m2_only fin|A2|={rec['m2_only']['fin_A20']} (max {rec['m2_only']['max_A20']}) | m1..8 fin|A2|={rec['m1_to_8']['fin_A20']} (max {rec['m1_to_8']['max_A20']}, maxA3={rec['m1_to_8']['max_A30']})", flush=True)

    # 3c. 2D N-convergence & multi-seed on Model A (N=60k, 200k, 600k + 4 seeds at 200k)
    for Np, seeds in [(60000, [11, 22]), (200000, [11, 22, 33, 44]), (600000, [11])]:
        for sd in seeds:
            Rs, phis, vRs, vphis, mts = sample_shu_disk_2d(potA, shuA, N=Np, seed=sd, quiet_m=None)
            ms = np.full(len(Rs), mts / len(Rs))
            res8 = run_polar2d(Rs, phis, vRs, vphis, ms, potA, kern8, t_end=260.0, dt=0.05, diag_dt=5.0,
                               V0=0.9, rc=0.5, p_vals=np.array([0.0]), m_diag=(2, 3))
            A2 = np.abs(res8["amps"][:, 0, 0])
            row = {"N": Np, "seed": sd, "max_A20": round(float(np.max(A2)), 4), "fin_A20": round(float(np.mean(A2[-10:])), 4)}
            ctrl_out["N_and_seed_convergence_2d"].append(row)
            print(f"  2D Conv N={Np:6d} seed={sd}: m1..8 max|A2|={row['max_A20']}, fin|A2|={row['fin_A20']}", flush=True)

    with open(os.path.join(base_dir, "results_2d_controls.json"), "w") as f:
        json.dump(ctrl_out, f, indent=2)
    print(f"\nALL LINEAR & 2D CONTROLS DONE in {(time.time()-t0)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
