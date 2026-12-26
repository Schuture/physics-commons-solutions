"""Master reproducible experiment driver for PC-005767:
Nonlinear Langmuir-wave saturation in ultra-dilute blazar pair beams.

Usage (MAX 2 CPU threads):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 run_all.py --part all

Checkpoints incrementally to submission/PC-005767/data/*.json after every block.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_k, "2")

import argparse
import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ion_response as ir
import kinetic_zakharov as kz
import wke_blazar as wb

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
FIG_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(DATA_DIR, exist_ok=True)


def save_json(name, obj):
    path = os.path.join(DATA_DIR, name)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=2)
    os.replace(tmp, path)
    print(f"[saved] {path}", flush=True)


def run_part_A():
    t0 = time.time()
    print("\n=== PART A: Unit & Conservation Tests ===", flush=True)
    p, r = ir.get_poles_tau1_K4()
    pole_check = ir.verify_poles(p, r, tau=1.0)
    kz_tests = kz.run_unit_tests()
    wke_cons = wb.check_nld_conservation()
    out = dict(pole_check=pole_check, kz_tests=kz_tests, wke_nld_conservation=wke_cons)
    save_json("unit_tests.json", out)
    print("  pole max_abs_err_real:", f"{pole_check['max_abs_err_real']:.3e}")
    print("  KZ plasmon cons err:  ", f"{kz_tests['plasmon_conservation_rel_err']:.3e}")
    print("  KZ kinetic MI rel err:", f"{kz_tests['mi_kinetic_rel_err']:.3e}")
    print("  KZ fluid MI rel err:  ", f"{kz_tests['mi_fluid_rel_err']:.3e}")
    print("  KZ 2-wave NLD rel err:", f"{kz_tests['nld_2wave_rel_err']:.3e}")
    print("  WKE NLD cons errs:    ", {k: f"{v:.2e}" for k, v in wke_cons.items()})
    print(f"  Part A elapsed: {time.time()-t0:.1f} s", flush=True)


def summarize_kz1d(r):
    k = r["k"]; S = r["spec_avg"]; kr = r["params"]["k_res"]
    pos = (k > 2.5 * kr) & (k < 0.22) & (S > 1e-18)
    slope = float(np.polyfit(np.log10(k[pos]), np.log10(S[pos]), 1)[0]) if np.sum(pos) > 5 else None
    kc = r["keff_sat"]
    Wc = r["W_cond_sat"]
    return dict(
        params=r["params"],
        W_sat=r["W_sat"],
        W_sat_max=r["W_sat_max"],
        W_cond_sat=Wc,
        W_res_sat=r["W_res_sat"],
        W_high_sat=r["W_high_sat"],
        keff_sat=kc,
        W_cond_over_3keff2=float(Wc / (3.0 * kc * kc)) if kc > 0 else None,
        W_cond_over_keff2=float(Wc / (kc * kc)) if kc > 0 else None,
        W_sat_over_memp=float(r["W_sat"] * kz.MU_PROTON),
        W_res_over_3kres2=float(r["W_res_sat"] / (3.0 * kr * kr)),
        P_in_sat=r["P_in_sat"],
        P_ll_sat=r["P_ll_sat"],
        E_inj_cum=r["E_inj_cum"],
        E_ll_cum=r["E_ll_cum"],
        E_coll_cum=r.get("E_coll_cum", 0.0),
        ll_fraction=float(r["E_ll_cum"] / max(r["E_inj_cum"], 1e-30)),
        plasmon_balance_rel_err=r["plasmon_balance_rel_err"],
        N_rms_sat=r["N_rms_sat"],
        high_k_slope=slope,
        ts=r["ts"][::max(1, len(r["ts"]) // 120)].tolist(),
        W_tot_ts=r["W_tot"][::max(1, len(r["ts"]) // 120)].tolist(),
        W_cond_ts=r["W_cond"][::max(1, len(r["ts"]) // 120)].tolist(),
        W_res_ts=r["W_res"][::max(1, len(r["ts"]) // 120)].tolist(),
        W_high_ts=r["W_high"][::max(1, len(r["ts"]) // 120)].tolist(),
        k_pos=k[(k > 0) & (k <= 0.45)].tolist(),
        spec_avg_pos=S[(k > 0) & (k <= 0.45)].tolist(),
    )


def run_part_B():
    t0 = time.time()
    print("\n=== PART B: 1D Kinetic-Zakharov PDE Suite ===", flush=True)
    out = dict(scale_scan=[], drive_scan=[], mode_ablation=[], convergence=[])

    # B1. Scale-separation scan at gamma0 = 1e-4, t_end = 1.6e5, dt = 2.0 (k_min = k_res/32)
    print("  [B1] Scale-separation scan (u_e/c = 0.05 -> 0.00625)...", flush=True)
    for ue, N in [(0.05, 1024), (0.025, 2048), (0.0125, 4096), (0.00625, 8192)]:
        L = 32.0 * 2.0 * np.pi / ue
        ts0 = time.time()
        r = kz.run_kz_1d(N=N, L=L, dt=2.0, t_end=1.6e5, mode="kinetic",
                         gamma0=1.0e-4, k_res=ue, W0_init=1e-6, snap_every=500)
        s = summarize_kz1d(r)
        s["elapsed_s"] = round(time.time() - ts0, 2)
        out["scale_scan"].append(s)
        save_json("kz1d_results.json", out)
        print(f"    ue/c={ue:.5f} N={N:4d}: W_sat={s['W_sat']:.3e} W_c={s['W_cond_sat']:.3e} W_c/(3keff2)={s['W_cond_over_3keff2']:.2f} W_r={s['W_res_sat']:.3e} ll_f={s['ll_fraction']:.3f} bal={s['plasmon_balance_rel_err']:+.1e} ({s['elapsed_s']}s)", flush=True)

    # B2. Drive-strength scan at u_e/c = 0.025 (subsonic -> supersonic transition!)
    print("  [B2] Drive-strength scan (u_e/c = 0.025)...", flush=True)
    L2 = 32.0 * 2.0 * np.pi / 0.025
    for g0, tend, dt in [(2.5e-5, 5.0e5, 4.0), (5.0e-5, 2.8e5, 2.0), (1.0e-4, 1.6e5, 2.0),
                         (2.0e-4, 9.0e4, 1.0), (4.0e-4, 5.0e4, 1.0)]:
        ts0 = time.time()
        r = kz.run_kz_1d(N=2048, L=L2, dt=dt, t_end=tend, mode="kinetic",
                         gamma0=g0, k_res=0.025, W0_init=1e-6, snap_every=400)
        s = summarize_kz1d(r)
        s["elapsed_s"] = round(time.time() - ts0, 2)
        out["drive_scan"].append(s)
        save_json("kz1d_results.json", out)
        print(f"    g0={g0:.1e}: W_sat={s['W_sat']:.3e} (W/(me/mp)={s['W_sat_over_memp']:.2f}) W_c/(3keff2)={s['W_cond_over_3keff2']:.2f} ll_f={s['ll_fraction']:.3f} slope={s['high_k_slope']} ({s['elapsed_s']}s)", flush=True)

    # B3. Mode ablation at u_e/c = 0.025, gamma0 = 1e-4
    print("  [B3] Ion-response ablation (kinetic vs fluid vs static)...", flush=True)
    for m in ("kinetic", "fluid", "static"):
        ts0 = time.time()
        r = kz.run_kz_1d(N=2048, L=L2, dt=1.0, t_end=1.6e5, mode=m,
                         gamma0=1.0e-4, k_res=0.025, W0_init=1e-6, snap_every=500)
        s = summarize_kz1d(r)
        s["elapsed_s"] = round(time.time() - ts0, 2)
        out["mode_ablation"].append(s)
        save_json("kz1d_results.json", out)
        print(f"    mode={m:8s}: W_sat={s['W_sat']:.3e} W_c={s['W_cond_sat']:.3e} W_r={s['W_res_sat']:.3e} W_h={s['W_high_sat']:.3e} ll_f={s['ll_fraction']:.3f} ({s['elapsed_s']}s)", flush=True)

    # B4. Convergence table at u_e/c = 0.025, gamma0 = 1e-4 (+1 refinement beyond headline N=2048, dt=1.0)
    print("  [B4] 1D KZ convergence (N, dt, L)...", flush=True)
    conv_cfgs = [
        ("N_1024", 1024, L2, 1.0),
        ("N_2048_head", 2048, L2, 1.0),
        ("N_4096_ref", 4096, L2, 1.0),
        ("dt_2.0", 2048, L2, 2.0),
        ("dt_0.5_ref", 2048, L2, 0.5),
        ("L_0.5x", 1024, 0.5 * L2, 1.0),
        ("L_2.0x_ref", 4096, 2.0 * L2, 1.0),
    ]
    for tag, N, L, dt in conv_cfgs:
        ts0 = time.time()
        r = kz.run_kz_1d(N=N, L=L, dt=dt, t_end=1.6e5, mode="kinetic",
                         gamma0=1.0e-4, k_res=0.025, W0_init=1e-6, snap_every=500)
        s = summarize_kz1d(r)
        s["tag"] = tag
        s["elapsed_s"] = round(time.time() - ts0, 2)
        out["convergence"].append(s)
        save_json("kz1d_results.json", out)
        print(f"    {tag:12s}: W_sat={s['W_sat']:.4e} W_c={s['W_cond_sat']:.4e} W_r={s['W_res_sat']:.4e} keff={s['keff_sat']:.4e} ll_f={s['ll_fraction']:.3f} ({s['elapsed_s']}s)", flush=True)

    print(f"  Part B elapsed: {time.time()-t0:.1f} s", flush=True)


def run_part_C():
    t0 = time.time()
    print("\n=== PART C: 2D Kinetic-Zakharov Supercritical Collapse Check ===", flush=True)
    out = []
    cfgs = [
        ("2D_kin_128", 128, 128, 1005.3, 2.0, 5.0e4, "kinetic"),
        ("2D_fl_128", 128, 128, 1005.3, 2.0, 5.0e4, "fluid"),
        ("2D_kin_256_head", 256, 256, 1005.3, 2.0, 4.0e4, "kinetic"),
        ("2D_kin_256_dt1_ref", 256, 256, 1005.3, 1.0, 3.0e4, "kinetic"),
    ]
    for tag, Nx, Ny, L, dt, tend, mode in cfgs:
        ts0 = time.time()
        r = kz.run_kz_2d(Nx=Nx, Ny=Ny, Lx=L, Ly=L, dt=dt, t_end=tend, mode=mode,
                         gamma0=1.5e-4, k_res=0.05, dk_par=0.015, W0_init=5e-5, snap_every=500)
        entry = dict(
            tag=tag, params=r["params"],
            W_sat=r["W_sat"], W_cond_sat=r["W_cond_sat"], W_high_sat=r["W_high_sat"],
            P_in_sat=r["P_in_sat"], P_ll_sat=r["P_ll_sat"],
            E_inj_cum=r["E_inj_cum"], E_ll_cum=r["E_ll_cum"],
            ll_fraction=float(r["E_ll_cum"] / max(r["E_inj_cum"], 1e-30)),
            plasmon_balance_rel_err=r["plasmon_balance_rel_err"],
            max_E2_peak=r["max_E2_peak"], min_N_peak=r["min_N_peak"],
            ts=r["ts"].tolist(), W_tot_ts=r["W_tot"].tolist(),
            W_cond_ts=r["W_cond"].tolist(), W_high_ts=r["W_high"].tolist(),
            Emax2_ts=r["Emax2"].tolist(), Nmin_ts=r["Nmin"].tolist(),
            k_centers=r["k_centers"].tolist(), spec_avg=r["spec_avg"].tolist(),
            elapsed_s=round(time.time() - ts0, 2),
        )
        out.append(entry)
        save_json("kz2d_results.json", out)
        print(f"  {tag:18s}: W_sat={entry['W_sat']:.3e} W_c={entry['W_cond_sat']:.3e} W_h={entry['W_high_sat']:.3e} max|E|^2={entry['max_E2_peak']:.3e} min_N={entry['min_N_peak']:.3f} ll_f={entry['ll_fraction']:.3f} ({entry['elapsed_s']}s)", flush=True)
    print(f"  Part C elapsed: {time.time()-t0:.1f} s", flush=True)


def compact_wke(r, label=""):
    return dict(
        label=label,
        T_e_eV=r["params"]["T_e_eV"], n_e=r["params"]["n_e"], n_b=r["params"]["n_b"],
        gamma_b=r["params"]["gamma_b"], nT_over_Ub=r["params"]["nT_over_Ub"],
        settings=r["settings"],
        steps=r["steps"], t_reached=r["t_reached"], kmax=r["kmax"],
        W_sat=r["W_sat"], W_max=r["W_max"],
        W_sat_over_nT=float(r["W_sat"] / r["params"]["nT_over_Ub"]),
        W_cond_sat=r["W_cond_sat"], W_high_sat=r["W_high_sat"],
        W_res_sat=float(np.mean(r["W_res"][r["ts"] >= 0.4 * r["t_reached"]])),
        P_avg_late_erg=float(r["P_avg_late"] * r["params"]["U_b"]),
        P_peak_erg=r["P_peak_erg"], t_peak=r["t_peak"],
        tau_rel=r["tau_rel"], tau_rel_over_tau_IC=r["tau_rel_over_tau_IC"],
        dtheta_final=r["dtheta_final_over_dtheta0"],
        E_inj_cum=r["E_inj_cum"], E_ll_cum=r["E_ll_cum"],
        E_coll_cum=r["E_coll_cum"], E_mi_cum=r["E_mi_cum"],
        mi_on_frac=r["mi_on_frac"],
        energy_bal_err=float((0.5 * r["E_inj_cum"] - (r["W_tot"][-1] + r["E_ll_cum"] + r["E_coll_cum"])) / max(0.5 * r["E_inj_cum"], 1e-30)),
    )


def run_part_D():
    t0 = time.time()
    print("\n=== PART D: 11-Decade Log-Grid 2D WKE Suite ===", flush=True)
    out = dict(vafin_benchmark=[], alawashra24_growth={},
               ablations=[], mi_sensitivity=[], convergence=[], phase_diagram=[], spectra_profiles={})

    # D1. Vafin+19 Tables 1 & 2 benchmark (all 6 cases, 3 NLD kernels)
    print("  [D1] Vafin+19 Tables 1 & 2 benchmark...", flush=True)
    vafin_cases = [
        (1, 1.0, False, 7.0e15, 4.0e11),
        (2, 5.0, False, 7.0e13, 3.0e11),
        (3, 8.0, False, 1.6e13, 2.0e11),
        (4, 1.0, True,  2.7e14, 7.0e11),
        (5, 0.8, True,  2.2e14, 7.0e11),
        (6, 0.3, True,  8.3e13, 7.0e11),
    ]
    for cid, Te, coll, ref, tend in vafin_cases:
        for km in ("vafin_appB", "vafin_exact_phi", "exact_kinetic"):
            r = wb.run_wke(T_e_eV=Te, with_coll=coll, with_nld=True, with_mi=False,
                           nld_model=km, N=400, t_end=tend, tol=5e-3, n_phi=48)
            c = compact_wke(r, f"Case{cid}_{km}")
            c["case_id"] = cid
            c["vafin19_tau_rel_ref"] = ref
            out["vafin_benchmark"].append(c)
            if km == "vafin_appB":
                print(f"    Case {cid} (Te={Te}, coll={coll}): appB tau={c['tau_rel']:.3e} (ref {ref:.2e}) W_max={c['W_max']:.3e}", flush=True)
            elif km == "exact_kinetic":
                print(f"      -> exact_kinetic: tau={c['tau_rel']:.3e}, W_max={c['W_max']:.3e}", flush=True)
            if cid == 1 and km in ("vafin_appB", "exact_kinetic"):
                out["spectra_profiles"][f"Case1_{km}"] = dict(
                    k=r["k"].tolist(), w_final=r["w_final"].tolist(),
                    ts=r["ts"][::max(1, len(r["ts"]) // 200)].tolist(),
                    W_tot=r["W_tot"][::max(1, len(r["ts"]) // 200)].tolist(),
                    P_over_Ub=r["P_over_Ub"][::max(1, len(r["ts"]) // 200)].tolist(),
                )
    save_json("wke_results.json", out)

    # D2. Alawashra+24 Eq. (B1) exact linear growth rate check
    print("  [D2] Alawashra+24 Eq. (B1) exact growth rate...", flush=True)
    kp_chk = np.geomspace(1e-3, 30.0, 20)
    wi_a, gavg = wb.compute_alawashra24_growth_max(kp_chk, n_e=1e-7, n_b=3e-22, angular_scale=1.0, n_gamma=160, n_theta=80)
    wi_v = 5.6e-6 * (3e-22 / 1e-20) / (1.0 + kp_chk ** 1.7)
    out["alawashra24_growth"] = dict(
        gamma_avg=gavg, k_perp=kp_chk.tolist(), wi_A24=wi_a.tolist(), wi_Vafin19=wi_v.tolist()
    )
    save_json("wke_results.json", out)

    # D3. 4-way + QL ablations (primary shell-local MI + total_lowk + condensate + supersonic!)
    print("  [D3] 4-way + QL ablations...", flush=True)
    abl_cfgs = [
        ("NLD_only_vafin_coll",     1.0,    True,  dict(with_nld=True,  with_mi=False, with_ql=False, nld_model="vafin_appB",    t_end=6e11)),
        ("NLD_only_kin_nocoll",     1.0,    False, dict(with_nld=True,  with_mi=False, with_ql=False, nld_model="exact_kinetic", t_end=4e11)),
        ("NLD_only_kin_coll",       1.0,    True,  dict(with_nld=True,  with_mi=False, with_ql=False, nld_model="exact_kinetic", t_end=6e11)),
        ("QL_only_coll",            1.0,    True,  dict(with_nld=False, with_mi=False, with_ql=True,                             t_end=5e11)),
        ("MI_sub_only_tot_coll",    1.0,    True,  dict(with_nld=False, with_mi=True,  with_ql=False, mi_thr_mode="subsonic",    mi_C_thr=3.0, mi_local_mode="total_lowk", t_end=3e10)),
        ("MI_sub_only_shell_coll",  1.0,    True,  dict(with_nld=False, with_mi=True,  with_ql=False, mi_thr_mode="subsonic",    mi_C_thr=3.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_shell_coll",   1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_shell_C1",     1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=1.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_shell_nocoll", 1.0,    False, dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_shell_vafin",  1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="vafin_appB",    mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_shell+QL",     1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=True,  nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_tot_coll",     1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="total_lowk", t_end=2e11)),
        ("NLD+MI_sub_tot+QL",       1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=True,  nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="total_lowk", t_end=2e11)),
        ("NLD+MI_sub_cond_coll",    1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="condensate", t_end=2e9)),
        ("NLD+MI_sup_coll",         1.0,    True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="supersonic", mi_C_thr=1.0, mi_local_mode="shell",    t_end=6e11)),
        ("NLD+MI_sub_shell_1e4K",   0.8617, True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="shell",      t_end=3e10)),
        ("NLD+MI_sub_tot_1e4K",     0.8617, True,  dict(with_nld=True,  with_mi=True,  with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="total_lowk", t_end=2e11)),
        # Also test exact A24-like 4x weaker growth rate (n_b_eff = 0.25 * 3e-22) with NLD+MI_sub(shell)
        ("NLD+MI_sub_shell_w4x",    0.8617, True,  dict(n_b=7.5e-23, with_nld=True, with_mi=True, with_ql=False, nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0, mi_local_mode="shell", t_end=1.2e11)),
    ]
    for label, Te, coll, kw in abl_cfgs:
        r = wb.run_wke(T_e_eV=Te, with_coll=coll, N=360, tol=5e-3, max_steps=60000, **kw)
        c = compact_wke(r, label)
        out["ablations"].append(c)
        print(f"    {label:24s}: W_sat={c['W_sat']:.3e} W_c={c['W_cond_sat']:.2e} W_r={c['W_res_sat']:.2e} tau/IC={c['tau_rel_over_tau_IC']:.2e} mi={c['mi_on_frac']:.2f} dth={c['dtheta_final']:.1f} bal={c['energy_bal_err']:+.1e}", flush=True)
        if label in ("NLD+MI_sub_shell_coll", "NLD+MI_sub_tot_coll", "NLD+MI_sub_cond_coll", "MI_sub_only_tot_coll"):
            out["spectra_profiles"][label] = dict(
                k=r["k"].tolist(), w_final=r["w_final"].tolist(),
                ts=r["ts"][::max(1, len(r["ts"]) // 200)].tolist(),
                W_tot=r["W_tot"][::max(1, len(r["ts"]) // 200)].tolist(),
                W_cond=r["W_cond"][::max(1, len(r["ts"]) // 200)].tolist(),
                W_high=r["W_high"][::max(1, len(r["ts"]) // 200)].tolist(),
                P_over_Ub=r["P_over_Ub"][::max(1, len(r["ts"]) // 200)].tolist(),
            )
    save_json("wke_results.json", out)

    # D4. MI operator sensitivity bracket on primary shell-local model
    print("  [D4] MI operator sensitivity bracket (shell)...", flush=True)
    for C_rate in [0.2, 1.0, 3.0]:
        for ktgt in [0.18, 0.25, 0.35]:
            for C_thr in [1.0, 3.0]:
                r = wb.run_wke(T_e_eV=1.0, with_coll=True, with_nld=True, with_mi=True,
                               nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=C_thr,
                               mi_C_rate=C_rate, mi_k_target_lamD=ktgt, mi_local_mode="shell",
                               N=280, t_end=2e10, tol=5e-3, max_steps=40000)
                out["mi_sensitivity"].append(compact_wke(r, f"Cr{C_rate}_k{ktgt}_Ct{C_thr}"))
    print(f"    completed {len(out['mi_sensitivity'])} sensitivity runs", flush=True)
    save_json("wke_results.json", out)

    # D5. WKE convergence table (N, tol, kmin, n_phi; includes 1 refinement beyond headline N=360/400)
    print("  [D5] WKE convergence table...", flush=True)
    for N, tol, kmin, nphi in [(200, 1e-2, 1e-8, 24), (280, 5e-3, 1e-8, 48), (360, 5e-3, 1e-8, 48),
                               (520, 2e-3, 1e-8, 48), (360, 5e-3, 1e-6, 48), (360, 5e-3, 1e-10, 48),
                               (360, 5e-3, 1e-8, 96)]:
        r1 = wb.run_wke(T_e_eV=1.0, with_coll=False, with_nld=True, with_mi=False,
                        nld_model="exact_kinetic", N=N, kmin=kmin, t_end=2e11, tol=tol, n_phi=nphi)
        r2 = wb.run_wke(T_e_eV=1.0, with_coll=True, with_nld=True, with_mi=True,
                        nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0,
                        mi_local_mode="shell", N=N, kmin=kmin, t_end=2e10, tol=tol, n_phi=nphi, max_steps=60000)
        row = dict(
            N=N, tol=tol, kmin=kmin, n_phi=nphi,
            nld_only_W_max=r1["W_max"], nld_only_tau_rel=r1["tau_rel"],
            nld_mi_W_sat=r2["W_sat"], nld_mi_W_cond=r2["W_cond_sat"],
            nld_mi_tau_rel=r2["tau_rel"], nld_mi_tau_over_IC=r2["tau_rel_over_tau_IC"],
            nld_mi_bal_err=compact_wke(r2)["energy_bal_err"],
        )
        out["convergence"].append(row)
        print(f"    N={N:3d} tol={tol:.0e} kmin={kmin:.0e} nphi={nphi:2d}: NLD W={row['nld_only_W_max']:.4e} tau={row['nld_only_tau_rel']:.3e} | NLD+MI W={row['nld_mi_W_sat']:.4e} tau/IC={row['nld_mi_tau_over_IC']:.3e} bal={row['nld_mi_bal_err']:+.1e}", flush=True)
    save_json("wke_results.json", out)

    # D6. 2D Phase diagram over (n_b, T_e)
    print("  [D6] 2D Phase diagram (n_b x T_e)...", flush=True)
    Te_grid = [0.3, 0.8617, 1.0, 5.0, 8.0]
    nb_grid = [3e-23, 1e-22, 3e-22, 1e-21, 3e-21, 1e-20]
    for Te in Te_grid:
        for nb in nb_grid:
            scale_t = 3e-22 / nb
            for mtag, kw in [
                ("NLD_only",        dict(with_nld=True, with_mi=False, mi_thr_mode="subsonic",   mi_local_mode="shell", t_end=min(4e11, 2e11 * scale_t))),
                ("NLD+MI_sub_sh",   dict(with_nld=True, with_mi=True,  mi_thr_mode="subsonic",   mi_C_thr=3.0, mi_local_mode="shell", t_end=min(6e10, 2e10 * scale_t))),
                ("NLD+MI_sub_tot",  dict(with_nld=True, with_mi=True,  mi_thr_mode="subsonic",   mi_C_thr=3.0, mi_local_mode="total_lowk", t_end=min(2e11, 1e11 * scale_t))),
                ("NLD+MI_sup",      dict(with_nld=True, with_mi=True,  mi_thr_mode="supersonic", mi_C_thr=1.0, mi_local_mode="shell", t_end=min(4e11, 2e11 * scale_t))),
            ]:
                r = wb.run_wke(T_e_eV=Te, n_b=nb, with_coll=True, nld_model="exact_kinetic",
                               N=240, tol=1e-2, max_steps=30000, **kw)
                c = compact_wke(r, mtag)
                c["model"] = mtag
                out["phase_diagram"].append(c)
        save_json("wke_results.json", out)
        print(f"    completed Te={Te} eV", flush=True)

    print(f"  Part D elapsed: {time.time()-t0:.1f} s", flush=True)


def make_plots():
    print("\n=== Generating Figures ===", flush=True)
    if os.path.exists(os.path.join(DATA_DIR, "kz1d_results.json")):
        d1 = json.load(open(os.path.join(DATA_DIR, "kz1d_results.json")))
        fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
        ax = axes[0, 0]
        for s in d1["scale_scan"]:
            ue = s["params"]["k_res"]
            ax.loglog(np.maximum(s["ts"], 1.0), s["W_tot_ts"], label=fr"$u_e/c={ue}$")
        ax.axhline(1.0 / kz.MU_PROTON, color="k", ls="--", lw=1, label=r"$m_e/m_p$")
        ax.set_xlabel(r"$\omega_p t$"); ax.set_ylabel(r"$W_{\rm tot}/(n_e T_e)$")
        ax.set_title("1D Kinetic-Zakharov: Scale Separation"); ax.legend(fontsize=8)

        ax = axes[0, 1]
        for s in d1["scale_scan"]:
            ue = s["params"]["k_res"]
            ax.loglog(np.array(s["k_pos"]) / ue, np.maximum(s["spec_avg_pos"], 1e-18), label=fr"$u_e/c={ue}$")
        ax.axvline(1.0, color="gray", ls=":", lw=1)
        ax.set_xlabel(r"$k / k_{\rm res}$"); ax.set_ylabel(r"$\langle |E_k|^2 \rangle / (n_e T_e)$")
        ax.set_title("Time-Averaged Spectra (NLD + MI Self-Consistent)")
        ax.set_ylim(1e-13, 1e-2); ax.legend(fontsize=8)

        ax = axes[1, 0]
        g0s = [s["params"]["gamma0"] for s in d1["drive_scan"]]
        ax.loglog(g0s, [s["W_sat"] for s in d1["drive_scan"]], "o-", label=r"$W_{\rm tot}$")
        ax.loglog(g0s, [s["W_cond_sat"] for s in d1["drive_scan"]], "s-", label=r"$W_{\rm cond}\,(k<0.9k_{\rm res})$")
        ax.loglog(g0s, [s["W_res_sat"] for s in d1["drive_scan"]], "^-", label=r"$W_{\rm res}$")
        ax.axhline(1.0 / kz.MU_PROTON, color="k", ls="--", lw=1, label=r"$m_e/m_p$")
        ax.axhline(3.0 * 0.025**2, color="r", ls=":", lw=1, label=r"$3(k_{\rm res}\lambda_D)^2$")
        ax.set_xlabel(r"$\gamma_0/\omega_p$"); ax.set_ylabel(r"Saturation $W/(n_e T_e)$")
        ax.set_title(r"Subsonic$\to$Supersonic Transition ($u_e/c=0.025$)"); ax.legend(fontsize=8)

        ax = axes[1, 1]
        for s in d1["mode_ablation"]:
            ax.loglog(np.maximum(s["ts"], 1.0), s["W_tot_ts"], label=s["params"]["mode"])
        ax.set_xlabel(r"$\omega_p t$"); ax.set_ylabel(r"$W_{\rm tot}/(n_e T_e)$")
        ax.set_title(r"Ion Response Ablation ($u_e/c=0.025, \gamma_0/\omega_p=10^{-4}$)"); ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig_kz1d_results.png"), dpi=160)
        plt.close(fig)

    if os.path.exists(os.path.join(DATA_DIR, "kz2d_results.json")):
        d2 = json.load(open(os.path.join(DATA_DIR, "kz2d_results.json")))
        fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
        for e in d2:
            if e["tag"] in ("2D_kin_256_head", "2D_fl_128", "2D_kin_128"):
                axes[0].semilogy(e["ts"], e["W_tot_ts"], label=e["tag"])
                axes[1].semilogy(e["ts"], e["Emax2_ts"], label=e["tag"])
                axes[2].loglog(e["k_centers"], np.maximum(e["spec_avg"], 1e-18), label=e["tag"])
        axes[0].set_title(r"2D KZ: $W_{\rm tot}/(n_e T_e)$"); axes[0].set_xlabel(r"$\omega_p t$")
        axes[1].set_title(r"2D KZ Caviton Peak $\max|E|^2$"); axes[1].set_xlabel(r"$\omega_p t$")
        axes[2].set_title(r"2D KZ Isotropic Spectrum"); axes[2].set_xlabel(r"$k\lambda_D$")
        axes[2].set_ylim(1e-12, 1e-1)
        for ax in axes: ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig_kz2d_collapse.png"), dpi=160)
        plt.close(fig)

    if os.path.exists(os.path.join(DATA_DIR, "wke_results.json")):
        dw = json.load(open(os.path.join(DATA_DIR, "wke_results.json")))
        fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.0))
        sp = dw["spectra_profiles"]
        for key, lbl in [("Case1_vafin_appB", "NLD only (Vafin+19)"),
                         ("Case1_exact_kinetic", "NLD only (exact kin.)"),
                         ("NLD+MI_sub_shell_coll", "NLD+MI sub (shell)"),
                         ("NLD+MI_sub_tot_coll", "NLD+MI sub (tot_lowk)")]:
            if key in sp:
                axes[0].loglog(np.maximum(sp[key]["ts"], 1e6), np.maximum(sp[key]["W_tot"], 1e-20), label=lbl)
                axes[1].loglog(sp[key]["k"], np.maximum(sp[key]["w_final"], 1e-25), label=lbl)
        axes[0].set_xlabel("t [s]"); axes[0].set_ylabel(r"$W_{\rm tot}/U_b$")
        axes[0].set_title(r"Wave Energy Evolution ($T_e=1$ eV)"); axes[0].legend(fontsize=7)
        axes[0].set_ylim(1e-8, 1e-1)
        axes[1].set_xlabel(r"$k_\perp c/\omega_p$"); axes[1].set_ylabel(r"$w_j / U_b$")
        axes[1].set_title("Final Wave Spectrum"); axes[1].legend(fontsize=7)
        axes[1].set_ylim(1e-20, 1e-1)

        vb = [x for x in dw["vafin_benchmark"] if x["label"].endswith("vafin_appB")]
        vk = [x for x in dw["vafin_benchmark"] if x["label"].endswith("exact_kinetic")]
        cids = [x["case_id"] for x in vb]
        axes[2].semilogy(cids, [x["vafin19_tau_rel_ref"] for x in vb], "ks-", label="Vafin+19 Tables 1-2")
        axes[2].semilogy(cids, [x["tau_rel"] for x in vb], "bo--", label="This WKE (App. B)")
        axes[2].semilogy(cids, [x["tau_rel"] for x in vk], "r^:", label="This WKE (exact kin.)")
        axes[2].axhline(2.5e13, color="gray", ls="--", lw=1, label=r"$\tau_{\rm IC}$")
        axes[2].set_xlabel("Vafin+19 Case ID"); axes[2].set_ylabel(r"$\tau_{\rm rel}$ [s]")
        axes[2].set_title("Benchmark vs Vafin+19 (1901.09640)"); axes[2].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig_wke_benchmark.png"), dpi=160)
        plt.close(fig)

        pd = dw["phase_diagram"]
        if pd:
            Tes = sorted(list({x["T_e_eV"] for x in pd}))
            nbs = sorted(list({x["n_b"] for x in pd}))
            fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
            for ax, mtag, title in zip(axes, ["NLD_only", "NLD+MI_sub_sh", "NLD+MI_sup"],
                                       ["NLD Only", "NLD + MI Subsonic (shell)", "NLD + MI Supersonic"]):
                Z = np.zeros((len(Tes), len(nbs)))
                for x in pd:
                    if x["model"] == mtag:
                        i = Tes.index(x["T_e_eV"]); j = nbs.index(x["n_b"])
                        Z[i, j] = np.log10(np.clip(x["tau_rel_over_tau_IC"], 1e-8, 1e6))
                im = ax.imshow(Z, origin="lower", aspect="auto", cmap="RdYlBu", vmin=-6, vmax=4)
                ax.set_xticks(range(len(nbs))); ax.set_xticklabels([f"{b:.0e}" for b in nbs], rotation=45, fontsize=7)
                ax.set_yticks(range(len(Tes))); ax.set_yticklabels([f"{t:g}" for t in Tes], fontsize=8)
                ax.set_xlabel(r"$n_b\,[\mathrm{cm}^{-3}]$"); ax.set_ylabel(r"$T_e\,[\mathrm{eV}]$")
                ax.set_title(title + r": $\log_{10}(\tau_{\rm rel}/\tau_{\rm IC})$")
                for i in range(len(Tes)):
                    for j in range(len(nbs)):
                        ax.text(j, i, f"{Z[i,j]:.1f}", ha="center", va="center", fontsize=6, color="k")
                fig.colorbar(im, ax=ax, shrink=0.85)
            fig.tight_layout()
            fig.savefig(os.path.join(FIG_DIR, "fig_phase_diagram.png"), dpi=160)
            plt.close(fig)
    print("[done] figures saved.", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", default="all", choices=["all", "A", "B", "C", "D", "plots"])
    args = ap.parse_args()
    t_all = time.time()
    if args.part in ("all", "A"):
        run_part_A()
    if args.part in ("all", "D"):
        run_part_D()
    if args.part in ("all", "B"):
        run_part_B()
    if args.part in ("all", "C"):
        run_part_C()
    if args.part in ("all", "plots"):
        make_plots()
    print(f"\nTotal run_all ({args.part}) elapsed: {time.time()-t_all:.1f} s", flush=True)


if __name__ == "__main__":
    main()
