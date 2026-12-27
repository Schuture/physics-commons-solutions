"""Streamlined 3D Live-Halo Multi-Resolution Convergence & Multi-Seed Suite for PC-000087.

Covers every convergence axis (going one size beyond standard 60k+60k / 100k+100k runs):
  1. Particle count: N_d = N_h = 30k, 160k (combining with 60k in sweep & 100k in benchmark!)
  2. Grid resolution: (N_R, N_z) = (80, 31) vs standard (56, 21) & (64, 25)
  3. Multipole order: l_max = 2, 6 vs standard l_max = 4
  4. Timestep: dt = 0.0625 vs standard dt = 0.125 & 0.10
  5. 3D Softening control (López Gómez+25): eps = 0.025, 0.100 vs standard 0.050
  6. Multi-seed robustness: seeds 101, 202 on G1 (V0=0.7, rc=0.5, Q=1.2) and
     G4_2C (V0=0.7, rc=1.0, Qw=1.6, fc=0.30, Qc=0.5) [combining with seed=42 from sweep]

Saves results to results_3d_convergence.json.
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
    out_path = os.path.join(base_dir, "results_3d_convergence.json")

    out = {
        "N_convergence_G1": [],
        "grid_lmax_dt_eps_G1": [],
        "multiseed_G1": [],
        "multiseed_G4_2C": [],
    }

    hd_05 = build_compressed_halo(V0=0.70, rc=0.50, rt=40.0, n_iter=7, n_r=150)
    hd_10 = build_compressed_halo(V0=0.70, rc=1.00, rt=40.0, n_iter=7, n_r=150)

    cyl_std = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                  m_list=(0, 2, 3, 4, 5, 6, 7, 8))
    sph_4 = build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=4)

    def save():
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    # 1. Particle-number convergence on G1: 30k+30k and 150k+150k (300k total -> beyond 60k & 100k!)
    print("=== 1. Particle-Count Convergence (G1: V0=0.70, rc=0.50, Q=1.2) ===", flush=True)
    for Np in [30000, 150000]:
        ts = time.time()
        dp, dv, md = build_disk_ic_3d(hd_05, [(1.2, 1.0, 0.10)], N_disk=Np, seed=42)
        hp, hv, hm = sample_compressed_halo_3d(hd_05, N_halo=Np, seed=101)
        res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_std, sph_4,
                           halo_m_active=(0, 2, 3, 4), live_halo=True, halo_pot_rigid=hd_05,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp[:, 2])
        summ.update({"N_disk": Np, "N_halo": Np, "wall_s": round(time.time() - ts, 1)})
        out["N_convergence_G1"].append(summ)
        print(f"  N={Np:6d}+{Np:6d} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, A2_in={summ['A2_inner_fin']:.4f}, t_bar={summ['t_bar_010']}, dLz={summ['dLz_disk_frac']:+.4f}, Lz_err={summ['Lz_tot_err']:.1e}", flush=True)
        save()

    # 2. Grid (80x31), l_max (2, 6), dt (0.0625), 3D softening (0.025, 0.100) at N=30k+30k
    print("\n=== 2. Grid, l_max, dt, and 3D Softening Convergence (G1, N=30k+30k) ===", flush=True)
    dp40, dv40, md40 = build_disk_ic_3d(hd_05, [(1.2, 1.0, 0.10)], N_disk=30000, seed=42)
    hp40, hv40, hm40 = sample_compressed_halo_3d(hd_05, N_halo=30000, seed=101)

    configs = [
        ("lmax=2",     56, 21, 0.050, 2, (0, 2),             0.125),
        ("lmax=6",     56, 21, 0.050, 6, (0, 2, 3, 4, 5, 6), 0.125),
        ("grid_80x31", 80, 31, 0.050, 4, (0, 2, 3, 4),       0.125),
        ("dt=0.0625",  56, 21, 0.050, 4, (0, 2, 3, 4),       0.0625),
        ("eps=0.025",  56, 21, 0.025, 4, (0, 2, 3, 4),       0.125),
        ("eps=0.100",  56, 21, 0.100, 4, (0, 2, 3, 4),       0.125),
    ]
    for lbl, NR, Nz, eps, lm, hm_act, dt_v in configs:
        ts = time.time()
        ck = cyl_std if (NR == 56 and Nz == 21 and eps == 0.050) else build_cyl3d_kernels(
            N_R=NR, N_z=Nz, R_in=0.02, R_out=7.5, z_max=1.2, eps=eps, m_list=(0, 2, 3, 4, 5, 6, 7, 8)
        )
        sg = sph_4 if lm == 4 else build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=lm)
        res = run_hybrid3d(dp40, dv40, md40, hp40, hv40, hm40, ck, sg,
                           halo_m_active=hm_act, live_halo=True, halo_pot_rigid=hd_05,
                           t_end=250.0, dt=dt_v, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp40[:, 2])
        summ.update({"config": lbl, "N_R": NR, "N_z": Nz, "eps": eps, "l_max": lm, "dt": dt_v,
                     "wall_s": round(time.time() - ts, 1)})
        out["grid_lmax_dt_eps_G1"].append(summ)
        print(f"  {lbl:11s} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, A2_in={summ['A2_inner_fin']:.4f}, t_bar={summ['t_bar_010']}, dLz={summ['dLz_disk_frac']:+.4f}, Lz_err={summ['Lz_tot_err']:.1e}", flush=True)
        save()

    # 3. Multi-seed robustness (2 extra seeds each, combining with seed=42 from sweep -> 3 seeds each!)
    print("\n=== 3. Multi-Seed Robustness (G1 and G4_2C, N=40k+40k) ===", flush=True)
    for sd in [101, 202]:
        ts = time.time()
        dp, dv, md = build_disk_ic_3d(hd_05, [(1.2, 1.0, 0.10)], N_disk=40000, seed=sd)
        hp, hv, hm = sample_compressed_halo_3d(hd_05, N_halo=40000, seed=sd + 500)
        res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_std, sph_4,
                           halo_m_active=(0, 2, 3, 4), live_halo=True, halo_pot_rigid=hd_05,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp[:, 2])
        summ.update({"seed": sd, "wall_s": round(time.time() - ts, 1)})
        out["multiseed_G1"].append(summ)
        print(f"  G1 seed={sd:3d} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, t_bar={summ['t_bar_010']}, dLz={summ['dLz_disk_frac']:+.4f}", flush=True)
        save()

    for sd in [101, 202]:
        ts = time.time()
        dp, dv, md = build_disk_ic_3d(hd_10, [(1.6, 0.70, 0.12), (0.5, 0.30, 0.04)], N_disk=40000, seed=sd)
        hp, hv, hm = sample_compressed_halo_3d(hd_10, N_halo=40000, seed=sd + 500)
        res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_std, sph_4,
                           halo_m_active=(0, 2, 3, 4), live_halo=True, halo_pot_rigid=hd_10,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp[:, 2])
        summ.update({"seed": sd, "wall_s": round(time.time() - ts, 1)})
        out["multiseed_G4_2C"].append(summ)
        print(f"  G4_2C seed={sd:3d} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, t_bar={summ['t_bar_010']}, dLz={summ['dLz_disk_frac']:+.4f}", flush=True)
        save()

    print(f"\nALL 3D CONVERGENCE DONE in {(time.time()-t0)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
