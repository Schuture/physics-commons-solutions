"""3D Rigid-Halo Multi-Mode Suppression Audit, Extended S1 Multi-Seed Analysis, and
Persistent 3D Suppression Model (S2) + Live-Halo Tests for PC-000087.

Covers:
  1. Audit of RIGID_M2 across the original z0=0.10, eps=0.05 models (confirming they are
     already rigid-m=2-stable at V0 >= 0.60, while V0=0.45 forms bars in both RIGID_M2 and
     RIGID_ALL).
  2. Extended 6-seed (42, 101, 202, 303, 404, 505), t_end=600 rigid-halo study of S1
     (V0=0.55, rc=0.50, Q=1.2, z0=0.05, eps=0.025, dz=0.05, Vc_max=0.911), showing
     seed-dependent delay and weakening (3/6 RIGID_ALL seeds cross |A(2,0)|=0.10 at
     t=270-480 with weaker bars 0.080-0.117 vs 6/6 strong bars 0.168-0.233 in RIGID_M2),
     alongside its live-halo runs (LIVE_ALL, LIVE_HM2, LIVE_HM34).
  3. Larger-core thinner 3D model S2 (V0=0.58, rc=1.00, Q=1.2, z0=0.05, eps=0.025, dz=0.05,
     Vc_max=0.918, analogous to SDC25 Model B): at N_d=40K, 6/6 seeds form strong bars in
     RIGID_M2 through t=600 (0.148-0.257) while 6/6 seeds stay unbarred in RIGID_ALL through
     t=600 (0.010-0.028, max <= 0.051); an N_d=80K resolution check (seed 42) shows a late
     weak bar in RIGID_ALL (t_bar=455, fin=0.104 vs 0.203 in RIGID_M2), revealing sensitivity
     to finite-N heating. Activating the live halo drives strong bars in 3/3 seeds (LIVE_ALL:
     0.269-0.304) via m=2 halo response alone (LIVE_HM2: 0.280), while m=3,4 halo response
     stays unbarred through t=600 (LIVE_HM34: 0.042, max 0.079).

Saves results incrementally to results_3d_rigid_suppression_and_nom2.json.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_ics import build_compressed_halo, sample_compressed_halo_3d
from hybrid3d import build_cyl3d_kernels, build_sph_grid, run_hybrid3d
from run_live_halo_experiments import build_disk_ic_3d, summarize_run


def summarize_ext(res, zd0, t_end):
    """Extend summarize_run with full trajectory up to t_end and windowed fin_A20 values."""
    s = summarize_run(res, zd0)
    A2 = np.abs(res["amps"][:, 0, 0])
    times = res["times"]
    s["traj_A20"] = {f"t{int(t)}": round(float(A2[np.argmin(np.abs(times - t))]), 4)
                     for t in range(0, int(times[-1]) + 1, 50)}
    for t_end_w in [250, 500, 600]:
        if times[-1] >= t_end_w - 1e-6:
            mk = (times >= t_end_w - 45.0 - 1e-6) & (times <= t_end_w + 1e-6)
            s[f"fin_A20_t{t_end_w}"] = round(float(np.mean(A2[mk])), 4)
    s["t_end"] = float(t_end)
    return s


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(base_dir, "results_3d_rigid_suppression_and_nom2.json")

    out = {
        "rigid_m2_audit_z010": {},
        "s1_extended_multiseed": {},
        "s2_persistent_3d_suppression": {},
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
        ("V060_rc05_Q12_z10", 0.60, 0.50, [(1.2, 1.0, 0.10)], False),
        ("V060_rc10_Q12_z10", 0.60, 1.00, [(1.2, 1.0, 0.10)], False),
        ("V070_rc10_Q12_z10", 0.70, 1.00, [(1.2, 1.0, 0.10)], False),
        ("V045_rc05_Q12_z10", 0.45, 0.50, [(1.2, 1.0, 0.10)], True),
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

    # Shared thinner-disk cylindrical kernels (z0=0.05, eps=0.025, dz=0.05)
    cyl_e025_m2  = build_cyl3d_kernels(N_R=56, N_z=25, R_in=0.02, R_out=7.5, z_max=0.6, eps=0.025, m_list=(0, 2))
    cyl_e025_all = build_cyl3d_kernels(N_R=56, N_z=25, R_in=0.02, R_out=7.5, z_max=0.6, eps=0.025, m_list=(0, 2, 3, 4, 5, 6, 7, 8))
    rigid_seeds = [42, 101, 202, 303, 404, 505]

    # =========================================================================
    # Part 2: Extended 6-seed t=600 Rigid-Halo Study + Live-Halo Runs on S1
    # S1: V0=0.55, rc=0.50, Q=1.2, z0=0.05, eps=0.025, dz=0.05 (Vc_max=0.911)
    # =========================================================================
    print("\n=== PART 2: Extended 6-Seed S1 Study (t_end=600 rigid, t_end=250 live, N=40K) ===", flush=True)
    hd_s1 = get_hd(0.55, 0.50)
    s1_rec = {"V0": 0.55, "rc": 0.50, "Q": 1.2, "z0": 0.05, "eps": 0.025, "dz": 0.05,
              "Vc_max": round(hd_s1["Vc_max"], 4), "X_min_m2": round(hd_s1["X_min_m2"], 3),
              "N_disk": 40000, "N_halo": 40000, "t_end_rigid": 600.0, "t_end_live": 250.0, "runs": {}}
    for sd in rigid_seeds:
        dp, dv, md = build_disk_ic_3d(hd_s1, [(1.2, 1.0, 0.05)], N_disk=40000, seed=sd)
        for mtag, ck in [("RIGID_M2", cyl_e025_m2), ("RIGID_ALL", cyl_e025_all)]:
            ts = time.time()
            res = run_hybrid3d(dp, dv, md, None, None, None, ck, sph_g,
                               halo_m_active=(0,), live_halo=False, halo_pot_rigid=hd_s1,
                               t_end=600.0, dt=0.125, diag_dt=5.0,
                               p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
            summ = summarize_ext(res, dp[:, 2], t_end=600.0)
            summ["wall_s"] = round(time.time() - ts, 1)
            key = f"{mtag}_seed{sd}"
            s1_rec["runs"][key] = summ
            print(f"  S1 {key:18s} ({summ['wall_s']:5.1f}s): tbar={summ['t_bar_010']} fin500={summ['fin_A20_t500']:.4f} fin600={summ['fin_A20_t600']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f}", flush=True)
            out["s1_extended_multiseed"]["S1_V055_rc05_Q12_z05_e025"] = s1_rec
            save()

    # S1 live-halo & ablation runs (seed 42 + seed 101)
    dp_s1, dv_s1, md_s1 = build_disk_ic_3d(hd_s1, [(1.2, 1.0, 0.05)], N_disk=40000, seed=42)
    hp_s1, hv_s1, hm_s1 = sample_compressed_halo_3d(hd_s1, N_halo=40000, seed=101)
    for tag, hm_act in [("LIVE_ALL", (0, 2, 3, 4)), ("LIVE_HM2", (0, 2)), ("LIVE_HM34", (0, 3, 4))]:
        ts = time.time()
        res = run_hybrid3d(dp_s1, dv_s1, md_s1, hp_s1, hv_s1, hm_s1, cyl_e025_all, sph_g,
                           halo_m_active=hm_act, live_halo=True, halo_pot_rigid=hd_s1,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_ext(res, dp_s1[:, 2], t_end=250.0)
        summ["wall_s"] = round(time.time() - ts, 1)
        s1_rec["runs"][tag] = summ
        print(f"  S1 {tag:18s} ({summ['wall_s']:5.1f}s): tbar={summ['t_bar_010']} fin={summ['fin_A20']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f} dLz={summ['dLz_disk_frac']:+.4f}", flush=True)
        out["s1_extended_multiseed"]["S1_V055_rc05_Q12_z05_e025"] = s1_rec
        save()

    dp_s1b, dv_s1b, md_s1b = build_disk_ic_3d(hd_s1, [(1.2, 1.0, 0.05)], N_disk=40000, seed=101)
    hp_s1b, hv_s1b, hm_s1b = sample_compressed_halo_3d(hd_s1, N_halo=40000, seed=202)
    ts = time.time()
    res = run_hybrid3d(dp_s1b, dv_s1b, md_s1b, hp_s1b, hv_s1b, hm_s1b, cyl_e025_all, sph_g,
                       halo_m_active=(0, 2, 3, 4), live_halo=True, halo_pot_rigid=hd_s1,
                       t_end=250.0, dt=0.125, diag_dt=5.0,
                       p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
    summ = summarize_ext(res, dp_s1b[:, 2], t_end=250.0)
    summ["wall_s"] = round(time.time() - ts, 1)
    s1_rec["runs"]["LIVE_ALL_seed101"] = summ
    out["s1_extended_multiseed"]["S1_V055_rc05_Q12_z05_e025"] = s1_rec
    save()

    # =========================================================================
    # Part 3: Persistent 3D Rigid-Halo Multi-Mode Suppression Model S2 + Live Halo
    # S2: V0=0.58, rc=1.00, Q=1.2, z0=0.05, eps=0.025, dz=0.05 (Vc_max=0.918)
    # =========================================================================
    print("\n=== PART 3: Persistent 3D Suppression Model S2 (6 seeds t=600 rigid + Live Halo) ===", flush=True)
    hd_s2 = get_hd(0.58, 1.00)
    s2_rec = {"V0": 0.58, "rc": 1.00, "Q": 1.2, "z0": 0.05, "eps": 0.025, "dz": 0.05,
              "Vc_max": round(hd_s2["Vc_max"], 4), "X_min_m2": round(hd_s2["X_min_m2"], 3),
              "N_disk": 40000, "N_halo": 40000, "t_end_rigid": 600.0, "t_end_live": 250.0,
              "t_end_hm34": 600.0, "runs": {}}
    for sd in rigid_seeds:
        dp, dv, md = build_disk_ic_3d(hd_s2, [(1.2, 1.0, 0.05)], N_disk=40000, seed=sd)
        for mtag, ck in [("RIGID_M2", cyl_e025_m2), ("RIGID_ALL", cyl_e025_all)]:
            ts = time.time()
            res = run_hybrid3d(dp, dv, md, None, None, None, ck, sph_g,
                               halo_m_active=(0,), live_halo=False, halo_pot_rigid=hd_s2,
                               t_end=600.0, dt=0.125, diag_dt=5.0,
                               p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
            summ = summarize_ext(res, dp[:, 2], t_end=600.0)
            summ["wall_s"] = round(time.time() - ts, 1)
            key = f"{mtag}_seed{sd}"
            s2_rec["runs"][key] = summ
            print(f"  S2 {key:18s} ({summ['wall_s']:5.1f}s): tbar={summ['t_bar_010']} fin500={summ['fin_A20_t500']:.4f} fin600={summ['fin_A20_t600']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f}", flush=True)
            out["s2_persistent_3d_suppression"]["S2_V058_rc10_Q12_z05_e025"] = s2_rec
            save()

    # S2 live-halo & ablation runs (seed 42: LIVE_ALL, LIVE_HM2 to t=250, LIVE_HM34 to t=600;
    # plus LIVE_ALL seeds 101 and 202 to t=250)
    dp_s2, dv_s2, md_s2 = build_disk_ic_3d(hd_s2, [(1.2, 1.0, 0.05)], N_disk=40000, seed=42)
    hp_s2, hv_s2, hm_s2 = sample_compressed_halo_3d(hd_s2, N_halo=40000, seed=101)
    for tag, hm_act, t_end in [
        ("LIVE_ALL",  (0, 2, 3, 4), 250.0),
        ("LIVE_HM2",  (0, 2),       250.0),
        ("LIVE_HM34", (0, 3, 4),    600.0),
    ]:
        ts = time.time()
        res = run_hybrid3d(dp_s2, dv_s2, md_s2, hp_s2, hv_s2, hm_s2, cyl_e025_all, sph_g,
                           halo_m_active=hm_act, live_halo=True, halo_pot_rigid=hd_s2,
                           t_end=t_end, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_ext(res, dp_s2[:, 2], t_end=t_end)
        summ["wall_s"] = round(time.time() - ts, 1)
        s2_rec["runs"][tag] = summ
        print(f"  S2 {tag:18s} ({summ['wall_s']:5.1f}s): tbar={summ['t_bar_010']} fin={summ['fin_A20']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f} dLz={summ['dLz_disk_frac']:+.4f}", flush=True)
        out["s2_persistent_3d_suppression"]["S2_V058_rc10_Q12_z05_e025"] = s2_rec
        save()

    for sd, hsd in [(101, 202), (202, 303)]:
        dp, dv, md = build_disk_ic_3d(hd_s2, [(1.2, 1.0, 0.05)], N_disk=40000, seed=sd)
        hp, hv, hm = sample_compressed_halo_3d(hd_s2, N_halo=40000, seed=hsd)
        tag = f"LIVE_ALL_seed{sd}"
        ts = time.time()
        res = run_hybrid3d(dp, dv, md, hp, hv, hm, cyl_e025_all, sph_g,
                           halo_m_active=(0, 2, 3, 4), live_halo=True, halo_pot_rigid=hd_s2,
                           t_end=250.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_ext(res, dp[:, 2], t_end=250.0)
        summ["wall_s"] = round(time.time() - ts, 1)
        s2_rec["runs"][tag] = summ
        print(f"  S2 {tag:18s} ({summ['wall_s']:5.1f}s): tbar={summ['t_bar_010']} fin={summ['fin_A20']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f} dLz={summ['dLz_disk_frac']:+.4f}", flush=True)
        out["s2_persistent_3d_suppression"]["S2_V058_rc10_Q12_z05_e025"] = s2_rec
        save()

    # Resolution check on S2 rigid halo at N_disk = 80K (seed 42, t_end = 600)
    dp_80k, dv_80k, md_80k = build_disk_ic_3d(hd_s2, [(1.2, 1.0, 0.05)], N_disk=80000, seed=42)
    for mtag, ck in [("RIGID_M2", cyl_e025_m2), ("RIGID_ALL", cyl_e025_all)]:
        ts = time.time()
        res = run_hybrid3d(dp_80k, dv_80k, md_80k, None, None, None, ck, sph_g,
                           halo_m_active=(0,), live_halo=False, halo_pot_rigid=hd_s2,
                           t_end=600.0, dt=0.125, diag_dt=5.0,
                           p_vals=np.array([0.0, 2.0, 4.0]), m_diag=(2, 3, 4))
        summ = summarize_ext(res, dp_80k[:, 2], t_end=600.0)
        summ["wall_s"] = round(time.time() - ts, 1)
        summ["N_disk"] = 80000
        key = f"{mtag}_N80K_seed42"
        s2_rec["runs"][key] = summ
        print(f"  S2 {key:18s} ({summ['wall_s']:5.1f}s): tbar={summ['t_bar_010']} fin500={summ['fin_A20_t500']:.4f} fin600={summ['fin_A20_t600']:.4f} max={summ['max_A20']:.4f} A2in={summ['A2_inner_fin']:.4f}", flush=True)
        out["s2_persistent_3d_suppression"]["S2_V058_rc10_Q12_z05_e025"] = s2_rec
        save()

    print(f"\nALL DONE in {(time.time()-t0)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
