"""3D Rigid-Halo Multi-Mode Suppression Audit and Genuine 3D Suppression + Live-Halo Test
for PC-000087.

Addresses Review Point 1:
  1. Audits RIGID_M2 across the original z0=0.10, eps=0.05 models (confirming they are already
     rigid-m=2-stable at V0 >= 0.60, while V0=0.45 forms bars in both RIGID_M2 and RIGID_ALL).
  2. Demonstrates a genuine 3D rigid-halo multi-mode suppression model (S1: V0=0.55, rc=0.50,
     Q=1.2, z0=0.05, eps=0.025, dz=0.05, Vc_max=0.911) where RIGID_M2 forms a bar and
     RIGID_ALL remains unbarred across two seeds, and tests its live-halo evolution including
     causal halo-harmonic ablation (LIVE_ALL, LIVE_HM2, LIVE_HM34).

Saves results incrementally to results_3d_rigid_suppression_and_nom2.json.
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
    out_path = os.path.join(base_dir, "results_3d_rigid_suppression_and_nom2.json")

    out = {
        "rigid_m2_audit_z010": {},
        "genuine_3d_suppression": {},
    }

    def save():
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    sph_g = build_sph_grid(n_r=140, r_in=0.02, r_out=48.0, l_max=4)
    hd_cache = {}

    def get_hd(V0, rc):
        if (V0, rc) not in hd_cache:
            hd_cache[(V0, rc)] = build_compressed_halo(V0=V0, rc=rc, rt=40.0, n_iter=7, n_r=150)
        return hd_cache[(V0, rc)]

    # =========================================================================
    # Part 1: Audit RIGID_M2 on z0=0.10, eps=0.05 models (N_d=40K, t_end=250)
    # =========================================================================
    print("=== PART 1: 3D RIGID_M2 Audit on z0=0.10, eps=0.05 Models (N_d=40K, t_end=250) ===", flush=True)
    cyl_m2_std  = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05, m_list=(0, 2))
    cyl_all_std = build_cyl3d_kernels(N_R=56, N_z=21, R_in=0.02, R_out=7.5, z_max=1.2, eps=0.05, m_list=(0, 2, 3, 4, 5, 6, 7, 8))

    audit_specs = [
        ("V060_rc05_Q12_z10",     0.60, 0.50, [(1.2, 1.0, 0.10)], False),
        ("V060_rc10_Q12_z10",     0.60, 1.00, [(1.2, 1.0, 0.10)], False),
        ("V070_rc10_Q12_z10",     0.70, 1.00, [(1.2, 1.0, 0.10)], False),
        ("V045_rc05_Q12_z10",     0.45, 0.50, [(1.2, 1.0, 0.10)], True),
    ]
    for name, V0, rc, comps, run_all in audit_specs:
        hd = get_hd(V0, rc)
        dp, dv, md = build_disk_ic_3d(hd, comps, N_disk=40000, seed=42)
        rec = {"V0": V0, "rc": rc, "Vc_max": round(hd["Vc_max"], 4), "comps": comps, "N_disk": 40000, "t_end": 250.0, "runs": {}}
        r_m2 = run_hybrid3d(dp, dv, md, None, None, None, cyl_m2_std, sph_g,
                            halo_m_active=(0,), live_halo=False, halo_pot_rigid=hd,
                            t_end=250.0, dt=0.125, diag_dt=5.0,
                            p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        s_m2 = summarize_run(r_m2, dp[:, 2])
        rec["runs"]["RIGID_M2"] = s_m2
        msg = f"  {name:24s} Vc={hd['Vc_max']:.3f}: RIGID_M2 fin={s_m2['fin_A20']:.4f} max={s_m2['max_A20']:.4f} A2in={s_m2['A2_inner_fin']:.4f}"
        if run_all or s_m2["max_A20"] >= 0.08:
            r_all = run_hybrid3d(dp, dv, md, None, None, None, cyl_all_std, sph_g,
                                 halo_m_active=(0,), live_halo=False, halo_pot_rigid=hd,
                                 t_end=250.0, dt=0.125, diag_dt=5.0,
                                 p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
            s_all = summarize_run(r_all, dp[:, 2])
            rec["runs"]["RIGID_ALL"] = s_all
            msg += f" | RIGID_ALL fin={s_all['fin_A20']:.4f} max={s_all['max_A20']:.4f} A2in={s_all['A2_inner_fin']:.4f}"
        print(msg, flush=True)
        out["rigid_m2_audit_z010"][name] = rec
        save()

    # =========================================================================
    # Part 2: Genuine 3D Rigid-Halo Multi-Mode Suppression + Live-Halo Tests
    # Uses N_z=25, z_max=0.6 (dz=0.05) and N=40K+40K, t_end=250
    # =========================================================================
    print("\n=== PART 2: Genuine 3D Rigid-Halo Multi-Mode Suppression + Live Halo (dz=0.05, N=40K+40K) ===", flush=True)
    cyl_e025_m2  = build_cyl3d_kernels(N_R=56, N_z=25, R_in=0.02, R_out=7.5, z_max=0.6, eps=0.025, m_list=(0, 2))
    cyl_e025_all = build_cyl3d_kernels(N_R=56, N_z=25, R_in=0.02, R_out=7.5, z_max=0.6, eps=0.025, m_list=(0, 2, 3, 4, 5, 6, 7, 8))

    # S1: V0=0.55, rc=0.50, Q=1.2, z0=0.05, eps=0.025 (Vc_max=0.911)
    hd_s1 = get_hd(0.55, 0.50)
    dp_s1, dv_s1, md_s1 = build_disk_ic_3d(hd_s1, [(1.2, 1.0, 0.05)], N_disk=40000, seed=42)
    hp_s1, hv_s1, hm_s1 = sample_compressed_halo_3d(hd_s1, N_halo=40000, seed=101)
    s1_rec = {"V0": 0.55, "rc": 0.50, "Q": 1.2, "z0": 0.05, "eps": 0.025, "dz": 0.05,
              "Vc_max": round(hd_s1["Vc_max"], 4), "X_min_m2": round(hd_s1["X_min_m2"], 3),
              "N_disk": 40000, "N_halo": 40000, "t_end": 250.0, "runs": {}}
    print(f"--- S1_V055_rc05_Q12_z05_e025 (Vc_max={hd_s1['Vc_max']:.3f}) ---", flush=True)
    for tag, is_live, ck, hm_act in [
        ("RIGID_M2",  False, cyl_e025_m2,  (0,)),
        ("RIGID_ALL", False, cyl_e025_all, (0,)),
        ("LIVE_ALL",  True,  cyl_e025_all, (0, 2, 3, 4)),
        ("LIVE_HM2",  True,  cyl_e025_all, (0, 2)),
        ("LIVE_HM34", True,  cyl_e025_all, (0, 3, 4)),
    ]:
        ts = time.time()
        res = run_hybrid3d(dp_s1, dv_s1, md_s1, hp_s1, hv_s1, hm_s1, ck, sph_g,
                           halo_m_active=hm_act, live_halo=is_live, halo_pot_rigid=hd_s1,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp_s1[:, 2])
        summ["wall_s"] = round(time.time() - ts, 1)
        s1_rec["runs"][tag] = summ
        print(f"  S1 {tag:10s} ({summ['wall_s']:5.1f}s): fin={summ['fin_A20']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f} tbar={summ['t_bar_010']} dLz={summ['dLz_disk_frac']:+.4f} sigRx={summ['sigR_ratio']:.2f}", flush=True)
        out["genuine_3d_suppression"]["S1_V055_rc05_Q12_z05_e025"] = s1_rec
        save()

    # Second seed check on S1 (seed=101)
    dp_s1b, dv_s1b, md_s1b = build_disk_ic_3d(hd_s1, [(1.2, 1.0, 0.05)], N_disk=40000, seed=101)
    hp_s1b, hv_s1b, hm_s1b = sample_compressed_halo_3d(hd_s1, N_halo=40000, seed=202)
    for tag, is_live, ck, hm_act in [
        ("RIGID_M2_seed101",  False, cyl_e025_m2,  (0,)),
        ("RIGID_ALL_seed101", False, cyl_e025_all, (0,)),
        ("LIVE_ALL_seed101",  True,  cyl_e025_all, (0, 2, 3, 4)),
    ]:
        ts = time.time()
        res = run_hybrid3d(dp_s1b, dv_s1b, md_s1b, hp_s1b, hv_s1b, hm_s1b, ck, sph_g,
                           halo_m_active=hm_act, live_halo=is_live, halo_pot_rigid=hd_s1,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_run(res, dp_s1b[:, 2])
        summ["wall_s"] = round(time.time() - ts, 1)
        s1_rec["runs"][tag] = summ
        print(f"  S1 {tag:17s} ({summ['wall_s']:5.1f}s): fin={summ['fin_A20']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f} tbar={summ['t_bar_010']} dLz={summ['dLz_disk_frac']:+.4f}", flush=True)
        out["genuine_3d_suppression"]["S1_V055_rc05_Q12_z05_e025"] = s1_rec
        save()

    print(f"\nALL DONE in {(time.time()-t0)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
