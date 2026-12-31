"""Particle-number convergence study on high-V_{c,max} live-halo boundary models
(B6: V0=0.80, rc=0.50; B5: V0=0.80, rc=1.00; B2: V0=0.75, rc=0.50), plus a
halo-vs-disk shot-noise separation run (50K disk + 200K halo) on B6.

Saves results incrementally to results_highN_boundary.json.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_ics import build_compressed_halo, sample_compressed_halo_3d
from hybrid3d import build_cyl3d_kernels, build_sph_grid, run_hybrid3d
from run_live_halo_experiments import build_disk_ic_3d, summarize_run


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(base_dir, "results_highN_boundary.json")

    cyl_all = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                  m_list=(0, 2, 3, 4, 5, 6, 7, 8))
    sph_g = build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=4)

    runs_spec = [
        # (label, V0, rc, Q, N_disk, N_halo, t_end)
        ("B6_V080_rc05_Q12_150k150k", 0.80, 0.50, 1.2, 150000, 150000, 340.0),
        ("B6_V080_rc05_Q12_50k200k",  0.80, 0.50, 1.2,  50000, 200000, 340.0),
        ("B5_V080_rc10_Q12_150k150k", 0.80, 1.00, 1.2, 150000, 150000, 340.0),
        ("B2_V075_rc05_Q12_150k150k", 0.75, 0.50, 1.2, 150000, 150000, 280.0),
    ]

    out = {}
    hd_cache = {}
    print("=== High-N Particle-Number Convergence on High-Vc_max & Hot-Disk Models ===", flush=True)

    for label, V0, rc, Qv, N_d, N_h, t_end in runs_spec:
        ts = time.time()
        if (V0, rc) not in hd_cache:
            hd_cache[(V0, rc)] = build_compressed_halo(V0=V0, rc=rc, rt=40.0, n_iter=7, n_r=150)
        hd = hd_cache[(V0, rc)]
        pot = hd["pot_disk_plane"]
        _, kap1 = pot.omega_kappa(1.0)
        X1 = float(kap1**2 / (2.0 * np.exp(-1.0)))

        dp, dv, md = build_disk_ic_3d(hd, [(Qv, 1.0, 0.10)], N_disk=N_d, seed=42)
        hp, hv, hm = sample_compressed_halo_3d(hd, N_halo=N_h, seed=101)
        n_h_in5 = int(np.sum(np.linalg.norm(hp, axis=1) < 5.0))

        res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_all, sph_g,
                           halo_m_active=(0, 2, 3, 4), live_halo=True, halo_pot_rigid=hd,
                           t_end=t_end, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp[:, 2])
        summ.update({
            "V0": V0, "rc": rc, "Q": Qv,
            "Vc_max": round(hd["Vc_max"], 4), "X_Rd": round(X1, 3),
            "N_disk": N_d, "N_halo": N_h, "N_halo_r_lt_5": n_h_in5,
            "t_end": t_end, "wall_s": round(time.time() - ts, 1),
        })
        out[label] = summ
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"  {label:28s} Vc={hd['Vc_max']:.3f} Nh<5={n_h_in5:5d} ({summ['wall_s']:5.1f}s): "
              f"fin={summ['fin_A20']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f} "
              f"tbar={summ['t_bar_010']} dLz={summ['dLz_disk_frac']:+.4f} Lz_err={summ['Lz_tot_err']:.1e} "
              f"traj={summ['traj_A20']}", flush=True)

    print(f"\nALL HIGH-N CONVERGENCE DONE in {(time.time()-t0)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
