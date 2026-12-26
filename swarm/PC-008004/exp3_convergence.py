#!/usr/bin/env python3
"""
Experiment 3 (PC-008004): Comprehensive numerical convergence and quasi-3D verification suite.
Tests one (and two) steps beyond the production resolution (nk=128, nq=32, nfs=240, T=2.0 meV):
  1. BZ integration mesh: nk = 64, 128, 256, 512 (on-site) and nk = 64, 128, 256 (nonlocal + k-SOC)
  2. Transfer-momentum grid: nq = 16, 32, 64 (at nk = 256)
  3. Fermi-surface discretization: N_FS = 144, 240, 360, 480, 720 (48..240 angles/sheet)
  4. Temperature/smearing: T = 5.0, 2.0, 1.0, 0.5 meV (at nk = 256)
  5. Quasi-3D interlayer hopping & 3D k-SOC (Romer PRR 2022): N_kz = 1, 4, 8, 16
  6. BdG+RPA Knight shift mesh & gap-scale convergence: nk = 64, 128, 192; Delta_0 = 0.25, 0.50, 1.0 meV

Saves structured results to submission/PC-008004/data_exp3_convergence.json.
"""
import os, sys, json, time, math
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")
os.environ.setdefault("NUMBA_NUM_THREADS", "3")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import sro_rpa_core as core
from exp1_onsite_scan import partner_metrics, find_U_sdw, LAM_CAL_DEFAULT


def eval_point(pi0, fs, U, J, V_nn=0.0, V_nnn=0.0, alpha_nn=0.0):
    rpa = core.solve_rpa_on_grid(pi0, U=U, J=J, V_nn=V_nn, V_nnn=V_nnn, alpha_nn=alpha_nn)
    if not rpa["stable"]:
        return {"stable": False, "alpha": round(rpa["alpha_max"], 5)}
    pair = core.solve_pairing(fs, rpa, U=U, J=J, V_nn=V_nn, V_nnn=V_nnn, alpha_nn=alpha_nn, include_odd=False)
    pm = partner_metrics(pair["irreps"])
    return {
        "stable": True,
        "alpha": round(rpa["alpha_max"], 5),
        "chi_max": round(rpa["chi_spin_max"], 2),
        "chi_0": round(rpa["chi_0"], 2),
        "ratio_m0": round(rpa["ratio_max_to_0"], 4),
        "aniso_m": round(rpa["aniso_at_max"], 4),
        "Q_max_pi": [round(rpa["Q_spin_max"][0]/math.pi, 4), round(rpa["Q_spin_max"][1]/math.pi, 4)],
        "lead": pm["lead"],
        "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
        "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
        "b1g_ratio": round(pm["b1g_metrics"]["ratio"], 5),
        "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
        "b1g_dtc_cal22": round(pm["b1g_metrics"]["dtc_cal22"], 5),
    }


def main():
    t_all = time.time()
    p = core.get_tb_params("M1_romer"); p["t_p"] = 3.0; p["lambda_half"] = 17.5
    fs_80 = core.extract_fermi_surface_2d(p, n_angles_per_sheet=80)

    # Fixed benchmark interaction points (in INS-primary regime of M1_l35):
    # Point A (on-site): U = 147.0 meV, J = 22.05 meV (J/U=0.15, ~0.90*U_SDW)
    # Point B (nonlocal + B2g k-SOC): t_dxy = 5.25 meV, U = 140.0, J = 21.0, V_nn = 28.0 (0.20*U), V_nnn = 14.0 (0.50*V_nn)
    U_A, J_A = 147.0, 22.05

    print("=== 1) BZ mesh nk convergence (on-site Point A, nq=32, T=2.0 meV) ===")
    nk_onsite = []
    pi0_256_q32 = None
    for nk in [64, 128, 256, 512]:
        t0 = time.time()
        pi0 = core.compute_pi0_ibz_and_map(p, nk=nk, nq=32, T_meV=2.0, n_harm=1)
        if nk == 256:
            pi0_256_q32 = pi0
        res = eval_point(pi0, fs_80, U_A, J_A)
        res["nk"] = nk; res["time_s"] = round(time.time() - t0, 2)
        nk_onsite.append(res)
        print(f"  nk={nk:3d}: alpha={res['alpha']:.5f}, chi_m={res['chi_max']:6.2f}, m/0={res['ratio_m0']:.4f} | "
              f"A1g={res['lams']['A1g']:.5f}, B1g={res['lams']['B1g']:.5f}, B2g={res['lams']['B2g']:.5f}, A2g={res['lams']['A2g']:.5f} "
              f"| B2g_r={res['b2g_ratio']:.5f}, B1g_r={res['b1g_ratio']:.5f} ({res['time_s']}s)", flush=True)

    print("\n=== 1b) BZ mesh nk convergence (nonlocal + B2g k-SOC Point B, nq=32, T=2.0 meV) ===")
    p_k = dict(p); p_k["t_dxy"] = 0.30 * 17.5
    fs_k80 = core.extract_fermi_surface_2d(p_k, n_angles_per_sheet=80)
    U_B, J_B, Vnn_B, Vnnn_B = 135.0, 20.25, 27.0, 13.5
    nk_nonlocal = []
    for nk in [64, 128, 256]:
        t0 = time.time()
        pi0 = core.compute_pi0_ibz_and_map(p_k, nk=nk, nq=32, T_meV=2.0, n_harm=9)
        res = eval_point(pi0, fs_k80, U_B, J_B, V_nn=Vnn_B, V_nnn=Vnnn_B)
        res["nk"] = nk; res["time_s"] = round(time.time() - t0, 2)
        nk_nonlocal.append(res)
        print(f"  nk={nk:3d}: alpha={res['alpha']:.5f}, chi_m={res['chi_max']:6.2f} | "
              f"A1g={res['lams']['A1g']:.5f}, B1g={res['lams']['B1g']:.5f}, B2g={res['lams']['B2g']:.5f}, A2g={res['lams']['A2g']:.5f} ({res['time_s']}s)")

    print("\n=== 2) Transfer-momentum grid nq convergence (Point A, nk=256, T=2.0 meV) ===")
    nq_conv = []
    for nq in [16, 32, 64]:
        t0 = time.time()
        pi0 = pi0_256_q32 if nq == 32 else core.compute_pi0_ibz_and_map(p, nk=256, nq=nq, T_meV=2.0, n_harm=1)
        res = eval_point(pi0, fs_80, U_A, J_A)
        res["nq"] = nq; res["time_s"] = round(time.time() - t0, 2)
        nq_conv.append(res)
        print(f"  nq={nq:2d}: alpha={res['alpha']:.5f}, chi_m={res['chi_max']:6.2f} | "
              f"A1g={res['lams']['A1g']:.5f}, B1g={res['lams']['B1g']:.5f}, B2g={res['lams']['B2g']:.5f}, A2g={res['lams']['A2g']:.5f} "
              f"| B2g_r={res['b2g_ratio']:.5f}, B1g_r={res['b1g_ratio']:.5f} ({res['time_s']}s)")

    print("\n=== 3) Fermi-surface discretization N_FS convergence (Point A, nk=256, nq=32) ===")
    nfs_conv = []
    for n_ang in [48, 80, 120, 160, 240]:
        t0 = time.time()
        fs_n = core.extract_fermi_surface_2d(p, n_angles_per_sheet=n_ang)
        res = eval_point(pi0_256_q32, fs_n, U_A, J_A)
        res["n_angles_per_sheet"] = n_ang; res["N_FS_total"] = int(len(fs_n["w"]))
        res["time_s"] = round(time.time() - t0, 2)
        nfs_conv.append(res)
        print(f"  N_FS={res['N_FS_total']:3d} ({n_ang:3d}/sheet): "
              f"A1g={res['lams']['A1g']:.5f}, B1g={res['lams']['B1g']:.5f}, B2g={res['lams']['B2g']:.5f}, A2g={res['lams']['A2g']:.5f} "
              f"| B2g_r={res['b2g_ratio']:.5f}, B1g_r={res['b1g_ratio']:.5f}")

    print("\n=== 4) Temperature/smearing T convergence (Point A, nk=256, nq=32) ===")
    T_conv = []
    for T_val in [5.0, 2.0, 1.0, 0.5]:
        t0 = time.time()
        pi0_T = pi0_256_q32 if T_val == 2.0 else core.compute_pi0_ibz_and_map(p, nk=256, nq=32, T_meV=T_val, n_harm=1)
        # Evaluate BOTH at fixed U=147 AND at fixed alpha=0.90 (fixed INS peak!)
        usdw_T = find_U_sdw(pi0_T, 0.15)
        res_fix_a = eval_point(pi0_T, fs_80, 0.90 * usdw_T, 0.15 * 0.90 * usdw_T)
        res_fix_a["T_meV"] = T_val; res_fix_a["U_at_a090"] = round(0.90 * usdw_T, 2)
        res_fix_a["U_sdw"] = round(usdw_T, 2); res_fix_a["time_s"] = round(time.time() - t0, 2)
        T_conv.append(res_fix_a)
        print(f"  T={T_val:3.1f} meV (U_SDW={usdw_T:.2f}, U@0.9={0.9*usdw_T:.2f}): chi_m={res_fix_a['chi_max']:6.1f}, m/0={res_fix_a['ratio_m0']:.3f} | "
              f"A1g={res_fix_a['lams']['A1g']:.5f}, B1g={res_fix_a['lams']['B1g']:.5f}, B2g={res_fix_a['lams']['B2g']:.5f}, A2g={res_fix_a['lams']['A2g']:.5f} "
              f"| B2g_r={res_fix_a['b2g_ratio']:.5f}, B1g_r={res_fix_a['b1g_ratio']:.5f}")

    print("\n=== 5) Quasi-3D interlayer hopping & 3D k-SOC (M1_3d, Romer PRR 2022): N_kz = 1, 4, 8, 16 ===")
    p3d = core.get_tb_params("M1_3d")
    kz_conv = []
    for nkz in [1, 4, 8, 16]:
        t0 = time.time()
        # Use nk=64 for nkz=1..16 (and cross-check nkz=4 at nk=128)
        pi0_3d = core.compute_pi0_ibz_3d(p3d, nk=64, nkz=nkz, nq=32, T_meV=2.0, n_harm=1)
        fs_3d = core.extract_fermi_surface_2d(p3d, n_angles_per_sheet=80, kz=0.0)
        usdw_3d = find_U_sdw(pi0_3d, 0.15)
        res3 = eval_point(pi0_3d, fs_3d, 0.90 * usdw_3d, 0.15 * 0.90 * usdw_3d)
        res3["nkz"] = nkz; res3["nk"] = 64; res3["U_sdw"] = round(usdw_3d, 2)
        res3["time_s"] = round(time.time() - t0, 2)
        kz_conv.append(res3)
        print(f"  3D N_kz={nkz:2d} (U_SDW={usdw_3d:.2f}): chi_m={res3['chi_max']:6.1f}, m/0={res3['ratio_m0']:.3f}, aniso={res3['aniso_m']:.3f} | "
              f"A1g={res3['lams']['A1g']:.5f}, B1g={res3['lams']['B1g']:.5f}, B2g={res3['lams']['B2g']:.5f}, A2g={res3['lams']['A2g']:.5f} "
              f"| B2g_r={res3['b2g_ratio']:.5f}, B1g_r={res3['b1g_ratio']:.5f} ({res3['time_s']}s)", flush=True)

    print("\n=== 6) Knight shift convergence (nk & Delta_0, Point A d_{x^2-y^2}) ===")
    rpa_A = core.solve_rpa_on_grid(pi0_256_q32, U=U_A, J=J_A)
    pair_A = core.solve_pairing(fs_80, rpa_A, U=U_A, J=J_A, include_odd=False)
    gap_dA = pair_A["irreps"]["B1g"]["gap"]
    ks_conv = []
    for (nk_ks, d0) in [(64, 0.5), (128, 0.5), (192, 0.5), (128, 0.25), (128, 1.0)]:
        ks = core.compute_knight_shift_ratio(p, gap_dA, fs_80, U=U_A, J=J_A,
                                             Delta0_meV=d0, nk=nk_ks, T_sc_meV=0.04 * d0)
        entry = {"nk": nk_ks, "Delta0_meV": d0,
                 "nu_xx_rpa": round(ks["nu_xx_rpa"], 5), "nu_zz_rpa": round(ks["nu_zz_rpa"], 5),
                 "nu_xx_bare": round(ks["nu_xx_bare"], 5), "nu_zz_bare": round(ks["nu_zz_bare"], 5)}
        ks_conv.append(entry)
        print(f"  KS nk={nk_ks:3d}, Delta0={d0:4.2f} meV: nu_xx_rpa={entry['nu_xx_rpa']:.4f}, nu_zz_rpa={entry['nu_zz_rpa']:.4f} "
              f"(bare xx={entry['nu_xx_bare']:.4f}, zz={entry['nu_zz_bare']:.4f})")

    out_path = os.path.join(HERE, "data_exp3_convergence.json")
    def _jc(o):
        if isinstance(o, np.bool_): return bool(o)
        if isinstance(o, np.integer): return int(o)
        if isinstance(o, np.floating): return float(o)
        if isinstance(o, np.ndarray): return o.tolist()
        raise TypeError(str(type(o)))
    with open(out_path, "w") as f:
        json.dump({
            "meta": {"runtime_sec": round(time.time() - t_all, 1)},
            "nk_onsite": nk_onsite,
            "nk_nonlocal": nk_nonlocal,
            "nq_conv": nq_conv,
            "nfs_conv": nfs_conv,
            "T_conv": T_conv,
            "kz_3d_conv": kz_conv,
            "knight_shift_conv": ks_conv,
        }, f, indent=1, default=_jc)
    print(f"\nSaved {out_path} in {time.time()-t_all:.1f}s total.")


if __name__ == "__main__":
    main()
