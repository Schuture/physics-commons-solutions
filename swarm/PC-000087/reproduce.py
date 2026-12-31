"""Unified reproduction entry point for PC-000087.

Usage:
  # Fast verification (~4 min on 2 cores): reproduces SC23 Kalnajs benchmark,
  # coupled disk+live-halo m=2 vs m=3,4 linear amplification, and key causal
  # 3D live-halo ablation (LIVE_ALL vs LIVE_HM2 vs LIVE_HM34 vs RIGID_ALL).
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 reproduce.py --mode quick

  # Full reproduction (runs all 8 scripts generating every JSON table):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 reproduce.py --mode full
"""
import argparse, os, subprocess, sys, time
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)


def run_quick():
    from disk_ics import (AxisymmetricPotential, build_compressed_halo,
                          solve_shu_df_exact_Q, sample_compressed_halo_3d)
    from kalnajs_matrix import KalnajsDiskSolver
    from coupled_halo_matrix import CoupledDiskHaloSolver
    from hybrid3d import build_cyl3d_kernels, build_sph_grid, run_hybrid3d
    from run_live_halo_experiments import build_disk_ic_3d, summarize_run

    t0 = time.time()
    print("=== QUICK VERIFICATION FOR PC-000087 ===", flush=True)

    # 1. SC23 Baseline Kalnajs eigenvalue benchmark
    potA = AxisymmetricPotential.from_cored_isothermal(V0=0.9, rc=0.5)
    shuA = solve_shu_df_exact_Q(potA, 1.2, reg_lambda=1e-4, n_q_iter=3)
    dsA = KalnajsDiskSolver(potA, shuA, m=2, eps=0.05, N_rad=48, n_basis=22, n_Rg=120, n_E=28, l_max=5)
    evA = dsA.max_real_eig_near_1(0.802 + 1j * 0.031)
    mA2 = dsA.find_modes(mOm_range=(0.5, 1.2), beta_range=(0.01, 0.08), n_Om=18, n_beta=8)
    print(f"[1] SC23 Baseline m=2: eig@(0.802+0.031i) = {evA.real:.4f}{evA.imag:+.4f}j, mode = ({mA2[0]['m_Omega_p']:.4f}, beta={mA2[0]['beta']:.5f})", flush=True)

    # 2. Coupled Disk + Live Halo linear selectivity on V0=0.70, rc=0.50, TwoComp (25% cold)
    hd07 = build_compressed_halo(V0=0.70, rc=0.50, rt=40.0, n_iter=7, n_r=150)
    pot07 = hd07["pot_disk_plane"]
    shu2c = [
        solve_shu_df_exact_Q(pot07, 1.4, reg_lambda=1e-4, mass_frac=0.75, n_q_iter=2),
        solve_shu_df_exact_Q(pot07, 0.5, reg_lambda=1e-4, mass_frac=0.25, n_q_iter=2),
    ]
    print(f"[2] Coupled Disk + Live Halo linear selectivity (V0=0.70, rc=0.50, 25% cold, Vc_max={hd07['Vc_max']:.3f}):", flush=True)
    for m in [2, 3, 4]:
        ds = KalnajsDiskSolver(pot07, shu2c, m=m, eps=0.05, N_rad=40, n_basis=18, n_Rg=85, n_E=24, l_max=4)
        cs = CoupledDiskHaloSolver(ds, hd07, l_list=[m], n_E_h=34, n_L_h=20, n_r_max=3)
        mr = cs.find_live_modes(mOm_range=(0.15*m, 1.0*m), beta_range=(0.004, 0.16), n_Om=18, n_beta=8, halo_weight=0.0)
        ml = cs.find_live_modes(mOm_range=(0.15*m, 1.0*m), beta_range=(0.004, 0.16), n_Om=18, n_beta=8, halo_weight=1.0)
        print(f"    m={m}: rigid beta={mr[0]['beta']:.4f} -> live beta={ml[0]['beta']:.4f} (f_halo={ml[0]['f_halo_re']:+.4f}{ml[0]['f_halo_im']:+.4f}j)", flush=True)

    # 3. 3D Hybrid causal ablation (N=40k+40k) on G1 (V0=0.70, rc=0.50, Q=1.2)
    print("[3] 3D Hybrid Live-Halo Causal Ablation (V0=0.70, rc=0.50, Q=1.2, N=40k+40k):", flush=True)
    cyl_all = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                  m_list=(0, 2, 3, 4, 5, 6, 7, 8))
    sph_g = build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=4)
    dp, dv, md = build_disk_ic_3d(hd07, [(1.2, 1.0, 0.10)], N_disk=40000, seed=42)
    hp, hv, hm = sample_compressed_halo_3d(hd07, N_halo=40000, seed=101)
    for tag, is_live, hm_act in [
        ("LIVE_ALL",  True,  (0, 2, 3, 4)),
        ("LIVE_HM2",  True,  (0, 2)),
        ("LIVE_HM34", True,  (0, 3, 4)),
        ("RIGID_ALL", False, (0,)),
    ]:
        res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_all, sph_g,
                           halo_m_active=hm_act, live_halo=is_live, halo_pot_rigid=hd07,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        s = summarize_run(res, dp[:, 2])
        print(f"    {tag:10s}: fin|A20|={s['fin_A20']:.4f}, max|A20|={s['max_A20']:.4f}, A2_in={s['A2_inner_fin']:.4f}, dLz_d={s['dLz_disk_frac']:+.4f}, Lz_err={s['Lz_tot_err']:.1e}", flush=True)
    print(f"Quick verification completed in {time.time()-t0:.1f}s.", flush=True)


def run_full():
    scripts = [
        "run_linear_and_2d.py",
        "run_coupled_linear_table.py",
        "run_coupled_linear_extensions.py",
        "run_live_halo_experiments.py",
        "run_3d_boundary_and_hotdisk.py",
        "run_3d_convergence.py",
        "run_3d_rigid_suppression_and_nom2.py",
        "run_highN_boundary_convergence.py",
    ]
    for sc in scripts:
        print(f"\n>>> Running {sc} <<<", flush=True)
        subprocess.check_call([sys.executable, "-u", os.path.join(BASE, sc)])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["quick", "full"], default="quick")
    args = p.parse_args()
    if args.mode == "quick":
        run_quick()
    else:
        run_full()
