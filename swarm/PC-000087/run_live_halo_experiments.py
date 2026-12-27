"""Master 3D Live-Halo vs Rigid-Halo Multi-Mode Bar-Suppression Experiment Suite for PC-000087.

Systematically tests whether and where higher-order spiral instabilities (m >= 3)
suppress bar formation in 3D live adiabatically compressed halos across:
  Group 1: SDC25 benchmark + causal halo-harmonic ablation (m_halo = {0}, {0,2}, {0,3,4}, {0..4})
  Group 2: Larger halo core radii rc/Rd = 1.0, 1.5 (gently rising rotation curves, high beta3/beta2)
  Group 3: Colder single-component disks (Q = 1.0 vs 1.2)
  Group 4: Two-component warm + dynamically cold disks (fixed total M_d = 1)

Every candidate is run in PAIRED configurations starting from IDENTICAL particle realizations:
  - LIVE_ALL   : 3D live halo (l<=4, m=0..4), unrestricted disk (m=0..8)
  - LIVE_M2    : 3D live halo (l<=4, m=0,2),  bar-only disk (m=0,2)
  - RIGID_ALL  : Static spherical halo,       unrestricted disk (m=0..8)  [on key controls]

Run with: OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 NUMBA_NUM_THREADS=3 python3 run_live_halo_experiments.py
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_ics import (build_compressed_halo, solve_shu_df_exact_Q, sample_shu_disk_2d,
                      sample_compressed_halo_3d)
from hybrid3d import (build_cyl3d_kernels, build_sph_grid, sample_disk_vertical_equilibrium,
                      run_hybrid3d)


def build_disk_ic_3d(hd, comps, N_disk=80000, seed=42):
    """Build 1- or 2-component 3D equilibrium disk in compressed halo hd.
    comps: list of tuples (Q_target, mass_frac, z0).
    """
    pot = hd["pot_disk_plane"]
    pos_list, vel_list, m_list = [], [], []
    for ic, (Qv, f_m, z0_c) in enumerate(comps):
        N_c = max(int(round(N_disk * f_m)), 1000)
        shu = solve_shu_df_exact_Q(pot, Qv, reg_lambda=1e-4, mass_frac=f_m, n_q_iter=2)
        Rd, phid, vRd, vphid, mtot_c = sample_shu_disk_2d(pot, shu, N=N_c, seed=seed + 17 * ic, quiet_m=None)
        mc = np.full(len(Rd), mtot_c / len(Rd))
        zc, vzc = sample_disk_vertical_equilibrium(Rd, mc, hd, z0=z0_c, seed=seed + 100 + 17 * ic)
        pos_c = np.column_stack([Rd * np.cos(phid), Rd * np.sin(phid), zc])
        vel_c = np.column_stack([vRd * np.cos(phid) - vphid * np.sin(phid),
                                 vRd * np.sin(phid) + vphid * np.cos(phid), vzc])
        pos_list.append(pos_c)
        vel_list.append(vel_c)
        m_list.append(mc)
    return np.vstack(pos_list), np.vstack(vel_list), np.concatenate(m_list)


def summarize_run(res, zd0):
    A2 = np.abs(res["amps"][:, 0, 0])
    A3 = np.abs(res["amps"][:, 1, 0])
    A4 = np.abs(res["amps"][:, 2, 0])
    # Also compute p-summed bar/spiral strength (handles wound modes + straight bars!)
    A2_tot = np.sqrt(np.mean(np.abs(res["amps"][:, 0, :])**2, axis=1))
    A3_tot = np.sqrt(np.mean(np.abs(res["amps"][:, 1, :])**2, axis=1))
    times = res["times"]
    Lz_tot = res["Lz_disk"] + res["Lz_halo"]
    dLz_err = float(np.max(np.abs(Lz_tot - Lz_tot[0])) / max(abs(Lz_tot[0]), 1e-12))
    dLz_disk = float((res["Lz_disk"][-1] - res["Lz_disk"][0]) / max(abs(res["Lz_disk"][0]), 1e-12))
    # Measure Q_eff(1-3.5 Rd) heating via sigR_mid ratio
    sigR0 = float(res["sigR_mid"][0])
    sigRend = float(res["sigR_mid"][-1])
    # Time when |A(2,0)| first exceeds 0.10 (bar formation time!)
    above = np.where(A2 >= 0.10)[0]
    t_bar = float(times[above[0]]) if len(above) > 0 else None
    # Measure final bar amplitude in inner disk (R < 3.0) centered on disk COM!
    dp = res["disk_pos"]
    x_cm = float(np.mean(dp[:, 0]))
    y_cm = float(np.mean(dp[:, 1]))
    z_cm = float(np.mean(dp[:, 2]))
    dx = dp[:, 0] - x_cm
    dy = dp[:, 1] - y_cm
    dz = dp[:, 2] - z_cm
    Rd_f = np.sqrt(dx**2 + dy**2)
    phi_f = np.arctan2(dy, dx)
    mk_in = Rd_f < 3.0
    A2_inner_fin = float(np.abs(np.mean(np.exp(2j * phi_f[mk_in]))))
    # Measure peak radial A2(R) in annuli!
    A2_ann = []
    for r0, r1 in [(0.3, 0.8), (0.8, 1.5), (1.5, 2.3), (2.3, 3.2)]:
        mk = (Rd_f >= r0) & (Rd_f < r1)
        if np.sum(mk) > 100:
            A2_ann.append(float(np.abs(np.mean(np.exp(2j * phi_f[mk])))))
    A2_max_ann = max(A2_ann) if A2_ann else 0.0

    # Sample trajectory at 50-time intervals
    traj = {f"t{int(t)}": round(float(A2[np.argmin(np.abs(times - t))]), 4)
            for t in [0, 50, 100, 150, 200, 250, 300] if t <= times[-1] + 1.0}
    return {
        "max_A20": round(float(np.max(A2)), 4),
        "fin_A20": round(float(np.mean(A2[-10:])), 4),
        "A2_inner_fin": round(A2_inner_fin, 4),
        "A2_max_ann": round(A2_max_ann, 4),
        "max_A30": round(float(np.max(A3)), 4),
        "max_A40": round(float(np.max(A4)), 4),
        "t_bar_010": t_bar,
        "dLz_disk_frac": round(dLz_disk, 5),
        "Lz_tot_err": float(f"{dLz_err:.2e}"),
        "sigR_ratio": round(sigRend / max(sigR0, 1e-8), 3),
        "z_rms0": round(float(np.sqrt(np.mean(zd0**2))), 4),
        "z_rms_fin": round(float(np.sqrt(np.mean(dz**2))), 4),
        "r_cm_fin": round(float(np.hypot(x_cm, y_cm)), 4),
        "z_cm_fin": round(abs(z_cm), 4),
        "traj_A20": traj,
    }


def main():
    t_start = time.time()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_live_halo_sweep.json")

    # Prebuild reusable kernels (N_R=56, N_z=21, eps=0.05; exclude m=1 COM shift on fixed grid!)
    cyl_all = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                  m_list=(0, 2, 3, 4, 5, 6, 7, 8))
    cyl_m2 = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                 m_list=(0, 2))
    sph_g = build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=4)

    # Experiment specifications: (name, rc, V0, comps, modes_to_run, t_end, N_d, N_h)
    experiments = [
        # Group 1: Causal halo-harmonic ablation on SDC25 bar-unstable host (rc=0.5, V0=0.70, Q=1.2)
        ("G1_SDC25_V070_rc05_Q12", 0.50, 0.70, [(1.2, 1.0, 0.10)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
            ("LIVE_HM2",     True,  "all", (0, 2)),       # unrestricted disk, ONLY m=2 halo live!
            ("LIVE_HM34",    True,  "all", (0, 3, 4)),    # unrestricted disk, ONLY m=3,4 halo live!
            ("RIGID_ALL",    False, "all", (0,)),
            ("RIGID_M2",     False, "m2",  (0,)),
        ], 250.0, 60000, 60000),

        # Group 2: Larger halo core radius rc/Rd = 1.0, 1.5 (high beta3/beta2 = 6..8, OLR3 inside CR2!)
        ("G2_Core_V060_rc10_Q12", 1.00, 0.60, [(1.2, 1.0, 0.10)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
            ("RIGID_ALL",    False, "all", (0,)),
        ], 250.0, 60000, 60000),

        ("G2_Core_V070_rc10_Q12", 1.00, 0.70, [(1.2, 1.0, 0.10)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
            ("RIGID_ALL",    False, "all", (0,)),
        ], 250.0, 60000, 60000),

        ("G2_Core_V070_rc15_Q12", 1.50, 0.70, [(1.2, 1.0, 0.10)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
        ], 250.0, 60000, 60000),

        # Group 3: Colder single-component disks (Q=1.0, beta3/beta2 = 7..10, beta4/beta2 = 12..18)
        ("G3_Cold_V070_rc05_Q10", 0.50, 0.70, [(1.0, 1.0, 0.10)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
        ], 250.0, 60000, 60000),

        ("G3_Cold_V070_rc10_Q10", 1.00, 0.70, [(1.0, 1.0, 0.10)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
        ], 250.0, 60000, 60000),

        # Group 4: Two-component warm + dynamically cold disks (fixed total M_d = 1!)
        ("G4_2C_V070_rc05_Qw14_fc00", 0.50, 0.70, [(1.4, 1.0, 0.12)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
        ], 250.0, 60000, 60000),

        ("G4_2C_V070_rc05_Qw14_fc25", 0.50, 0.70, [(1.4, 0.75, 0.12), (0.5, 0.25, 0.04)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
            ("RIGID_ALL",    False, "all", (0,)),
        ], 250.0, 60000, 60000),

        ("G4_2C_V070_rc10_Qw16_fc30", 1.00, 0.70, [(1.6, 0.70, 0.12), (0.5, 0.30, 0.04)], [
            ("LIVE_ALL",     True,  "all", (0, 2, 3, 4)),
            ("LIVE_M2_ONLY", True,  "m2",  (0, 2)),
            ("RIGID_ALL",    False, "all", (0,)),
        ], 250.0, 60000, 60000),
    ]

    all_results = {}
    halo_cache = {}

    for name, rc, V0, comps, modes, t_end, N_d, N_h in experiments:
        key_h = (rc, V0)
        if key_h not in halo_cache:
            hd = build_compressed_halo(V0=V0, rc=rc, rt=40.0, n_iter=7, n_r=150)
            hpos, hvel, mh = sample_compressed_halo_3d(hd, N_halo=N_h, seed=101)
            halo_cache[key_h] = (hd, hpos, hvel, mh)
        hd, hpos, hvel, mh = halo_cache[key_h]
        pot = hd["pot_disk_plane"]
        _, kap1 = pot.omega_kappa(1.0)
        X1 = float(kap1**2 / (2.0 * np.exp(-1.0)))

        dpos, dvel, md = build_disk_ic_3d(hd, comps, N_disk=N_d, seed=42)
        print(f"\n=== {name} (rc={rc}, V0={V0}, Vc_max={hd['Vc_max']:.3f}, X1={X1:.2f}, comps={comps}) ===", flush=True)

        exp_res = {
            "rc": rc, "V0": V0, "Vc_max": round(hd["Vc_max"], 4), "X_Rd": round(X1, 3),
            "M_halo": round(hd["M_halo_tot"], 3), "comps": comps,
            "N_disk": N_d, "N_halo": N_h, "t_end": t_end,
            "runs": {},
        }
        for tag, is_live, cyl_type, hm_act in modes:
            ck = cyl_all if cyl_type == "all" else cyl_m2
            tr0 = time.time()
            res = run_hybrid3d(dpos, dvel, md, hpos, hvel, mh, ck, sph_g,
                               halo_m_active=hm_act, live_halo=is_live, halo_pot_rigid=hd,
                               t_end=t_end, dt=0.125, diag_dt=5.0,
                               p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
            summ = summarize_run(res, dpos[:, 2])
            summ["wall_s"] = round(time.time() - tr0, 1)
            exp_res["runs"][tag] = summ
            print(f"  {tag:13s} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, A2_in={summ['A2_inner_fin']:.4f}, max|A30|={summ['max_A30']:.4f}, t_bar={summ['t_bar_010']}, dLz_d={summ['dLz_disk_frac']:+.4f}, sigR_x={summ['sigR_ratio']:.2f}, Lz_err={summ['Lz_tot_err']:.1e}", flush=True)

        all_results[name] = exp_res
        # Save incrementally after every experiment group!
        with open(out_path, "w") as f:
            json.dump(all_results, f, indent=2)

    print(f"\nALL DONE in {(time.time() - t_start)/60.0:.1f} min. Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
