"""Test 1 (Live-Halo Stability Boundary Sliver & Even-Harmonic Isolation)
and Test 2 (Hot-Disk Causal Proof of Mechanism at Q = 1.6, 2.0) for PC-000087.

Saves results to results_3d_boundary_and_hotdisk.json.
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
    out_path = os.path.join(base_dir, "results_3d_boundary_and_hotdisk.json")

    cyl_all = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                  m_list=(0, 2, 3, 4, 5, 6, 7, 8))
    cyl_even = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05,
                                   m_list=(0, 2, 4, 6, 8))
    sph_g = build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=4)

    out = {"boundary_even_vs_all": {}, "hot_disk_mechanism": {}}
    halo_cache = {}
    N_d, N_h = 50000, 50000

    def get_halo(rc, V0):
        k = (rc, V0)
        if k not in halo_cache:
            hd = build_compressed_halo(V0=V0, rc=rc, rt=40.0, n_iter=7, n_r=150)
            hp, hv, hm = sample_compressed_halo_3d(hd, N_halo=N_h, seed=101)
            halo_cache[k] = (hd, hp, hv, hm)
        return halo_cache[k]

    # =====================================================================
    # Test 1: Boundary sliver search (LIVE_ALL vs LIVE_EVEN = m=0,2,4,6,8)
    # =====================================================================
    print("=== TEST 1: Live-Halo Boundary Sliver (LIVE_ALL vs LIVE_EVEN) ===", flush=True)
    boundary_specs = [
        ("B1_V070_rc05_Q12",      0.50, 0.70, [(1.2, 1.0, 0.10)], 250.0),
        ("B2_V075_rc05_Q12",      0.50, 0.75, [(1.2, 1.0, 0.10)], 280.0),
        ("B3_V075_rc05_2C_fc25",  0.50, 0.75, [(1.4, 0.75, 0.12), (0.5, 0.25, 0.04)], 280.0),
        ("B4_V075_rc10_Q12",      1.00, 0.75, [(1.2, 1.0, 0.10)], 280.0),
        ("B5_V080_rc10_Q12",      1.00, 0.80, [(1.2, 1.0, 0.10)], 340.0),
        ("B6_V080_rc05_Q12_long", 0.50, 0.80, [(1.2, 1.0, 0.10)], 340.0),
    ]
    for name, rc, V0, comps, t_end in boundary_specs:
        hd, hp, hv, hm = get_halo(rc, V0)
        pot = hd["pot_disk_plane"]
        _, kap1 = pot.omega_kappa(1.0)
        X1 = float(kap1**2 / (2.0 * np.exp(-1.0)))
        dp, dv, md = build_disk_ic_3d(hd, comps, N_disk=N_d, seed=42)
        rec = {"rc": rc, "V0": V0, "Vc_max": round(hd["Vc_max"], 4), "X_Rd": round(X1, 3),
               "comps": comps, "t_end": t_end, "N_d": N_d, "N_h": N_h, "runs": {}}
        print(f"\n--- {name} (rc={rc}, V0={V0}, Vc_max={hd['Vc_max']:.3f}, X1={X1:.2f}, t_end={t_end}) ---", flush=True)
        for tag, ck, hm_act in [
            ("LIVE_ALL",  cyl_all,  (0, 2, 3, 4)),
            ("LIVE_EVEN", cyl_even, (0, 2, 4)),
        ]:
            ts = time.time()
            res = run_hybrid3d(dp, dv, md, hp, hv, hm, ck, sph_g,
                               halo_m_active=hm_act, live_halo=True, halo_pot_rigid=hd,
                               t_end=t_end, dt=0.125, diag_dt=5.0,
                               p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
            summ = summarize_run(res, dp[:, 2])
            summ["wall_s"] = round(time.time() - ts, 1)
            rec["runs"][tag] = summ
            print(f"  {tag:10s} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, A2_in={summ['A2_inner_fin']:.4f}, max|A30|={summ['max_A30']:.4f}, t_bar={summ['t_bar_010']}, dLz_d={summ['dLz_disk_frac']:+.4f}", flush=True)
        out["boundary_even_vs_all"][name] = rec
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    # =====================================================================
    # Test 2: Hot-disk proof of mechanism (V0=0.70, rc=0.50 at Q=1.6, 2.0, 2.5!)
    # =====================================================================
    print("\n=== TEST 2: Hot-Disk Mechanism Proof (V0=0.70, rc=0.50, Q=1.6, 2.0, 2.5) ===", flush=True)
    hd, hp, hv, hm = get_halo(0.50, 0.70)
    for Q_hot in [1.6, 2.0, 2.5]:
        dp, dv, md = build_disk_ic_3d(hd, [(Q_hot, 1.0, 0.10)], N_disk=N_d, seed=42)
        rec = {"rc": 0.50, "V0": 0.70, "Q": Q_hot, "Vc_max": round(hd["Vc_max"], 4), "runs": {}}
        for tag, is_live in [("LIVE_ALL", True), ("RIGID_ALL", False)]:
            ts = time.time()
            res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_all, sph_g,
                               halo_m_active=(0, 2, 3, 4), live_halo=is_live, halo_pot_rigid=hd,
                               t_end=280.0, dt=0.125, diag_dt=5.0,
                               p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
            summ = summarize_run(res, dp[:, 2])
            summ["wall_s"] = round(time.time() - ts, 1)
            rec["runs"][tag] = summ
            print(f"  Q={Q_hot:.1f} {tag:10s} ({summ['wall_s']:5.1f}s): fin|A20|={summ['fin_A20']:.4f}, max|A20|={summ['max_A20']:.4f}, A2_in={summ['A2_inner_fin']:.4f}, t_bar={summ['t_bar_010']}, dLz_d={summ['dLz_disk_frac']:+.4f}", flush=True)
        out["hot_disk_mechanism"][f"Q_{Q_hot:.1f}"] = rec
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print(f"\nDONE boundary & hot-disk tests in {(time.time()-t0)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
