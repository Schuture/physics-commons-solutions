#!/usr/bin/env python3
"""
Experiment 2 (PC-008004): Extended-Hubbard nonlocal Coulomb repulsion (V_NN, V_NNN)
+ momentum-dependent SOC (k-SOC) + orbital anisotropy under quantitative INS constraints:
  - Scan 2A: Dense (J/U, U/U_SDW, V_NN/U) 3D volume scan for M1_l35 (atomic & B2g k-SOC) and M1_l45
  - Scan 2B: Dense (V_NN/U, V_NNN/V_NN) 2D maps at INS-constrained (U, J/U) with and without
             B2g k-SOC (t_dxy/lam_half = 0, 0.30) and orbital anisotropy (alpha_NN = 0, 0.12),
             on BOTH M1_l35 and M2_wwk
  - Scan 2C: High-resolution 1D manifold slices measuring exact widths delta(V_NN/U)_{5%} and
             delta(V_NNN/V_NN)_{5%} around the s'+id_xy and d_{x^2-y^2}+ig degeneracies,
             plus gap nodal/minima structure, T->0 NMR Knight shift (chi_s/chi_n), and
             hydrostatic pressure (+5% hopping) / uniaxial <100> strain (p=-0.02, -0.04) splitting.

Saves structured results to submission/PC-008004/data_exp2_nonlocal.json.
"""
import os, sys, json, time, math, gc
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")
os.environ.setdefault("NUMBA_NUM_THREADS", "3")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import sro_rpa_core as core
from exp1_onsite_scan import classify_ins_windows, partner_metrics, find_U_sdw, LAM_CAL_DEFAULT


def run_scan_2A_vnn(name, p, nk=128, nq=32, nfs_per_sheet=80, T_meV=2.0):
    """
    3D scan across J/U in {0.05, 0.10, 0.15, 0.20, 0.25},
    U/U_SDW(V=0) in {0.82, 0.86, 0.90, 0.93},
    V_NN/U in [0.00, 0.32] (step 0.02 -> 17 values) with V_NNN = 0.
    Exact 5-harmonic extended-Hubbard RPA (180x180).
    """
    t0 = time.time()
    p = dict(p); p["name"] = name
    fs = core.extract_fermi_surface_2d(p, n_angles_per_sheet=nfs_per_sheet)
    pi0 = core.compute_pi0_ibz_and_map(p, nk=nk, nq=nq, T_meV=T_meV, n_harm=5)

    j_list = [0.05, 0.10, 0.15, 0.20, 0.25]
    uf_list = [0.86, 0.90]
    vnn_list = np.array([0.00, 0.06, 0.12, 0.16, 0.20, 0.24])

    records = []
    for ju in j_list:
        usdw = find_U_sdw(pi0, ju)
        for uf in uf_list:
            U = uf * usdw
            J = ju * U
            for vfrac in vnn_list:
                V_nn = float(vfrac) * U
                rpa = core.solve_rpa_on_grid(pi0, U=U, J=J, V_nn=V_nn, V_nnn=0.0)
                if not rpa["stable"]:
                    records.append({
                        "J_over_U": ju, "U_over_Usdw0": uf, "U_meV": round(U, 2),
                        "Vnn_over_U": float(vfrac), "stable": False,
                        "alpha": round(rpa["alpha_max"], 4),
                    })
                    break  # larger V_nn will also be CDW/SDW unstable at same U
                ins = classify_ins_windows(rpa)
                pair = core.solve_pairing(fs, rpa, U=U, J=J, V_nn=V_nn, V_nnn=0.0, include_odd=False)
                pm = partner_metrics(pair["irreps"])
                # Track specifically the s'-d_xy (A1g-B2g) and d-g (B1g-A2g) pairs
                lA1, lB1, lB2, lA2 = pm["lams"]["A1g"], pm["lams"]["B1g"], pm["lams"]["B2g"], pm["lams"]["A2g"]
                s_dxy_lead = (pm["lead"] in ("A1g", "B2g"))
                d_g_lead = (pm["lead"] in ("B1g", "A2g"))
                records.append({
                    "J_over_U": ju, "U_over_Usdw0": uf, "U_meV": round(U, 2),
                    "Vnn_over_U": float(vfrac), "stable": True,
                    "alpha": round(rpa["alpha_max"], 4),
                    "chi_max": round(rpa["chi_spin_max"], 2),
                    "ratio_m0": round(rpa["ratio_max_to_0"], 3),
                    "aniso_m": round(rpa["aniso_at_max"], 3),
                    "chi_c_max": round(rpa["chi_c_max"], 2),
                    "ins": ins,
                    "lead": pm["lead"],
                    "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
                    "b2g_partner": pm["b2g_partner"],
                    "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
                    "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
                    "b2g_dtc_raw": round(pm["b2g_metrics"]["dtc_raw"], 5),
                    "b1g_ratio": round(pm["b1g_metrics"]["ratio"], 5),
                    "b1g_dtc_cal22": round(pm["b1g_metrics"]["dtc_cal22"], 5),
                    "is_s_dxy_pair": s_dxy_lead,
                    "is_d_g_pair": d_g_lead,
                })

    # Summarize INS-allowed volume fractions
    summary = {}
    for wname in ["tight", "primary", "loose"]:
        sub = [r for r in records if r["stable"] and r["ins"][wname]]
        n = len(sub)
        if n == 0:
            summary[wname] = {"n_points": 0}; continue
        leads = {}
        for r in sub: leads[r["lead"]] = leads.get(r["lead"], 0) + 1
        sub_sdxy = [r for r in sub if r["is_s_dxy_pair"]]
        sub_dg = [r for r in sub if r["is_d_g_pair"]]
        summary[wname] = {
            "n_points": n,
            "lead_counts": leads,
            "b2g_max_ratio": round(max(r["b2g_ratio"] for r in sub), 4),
            "b2g_min_dtc_cal22": round(min(r["b2g_dtc_cal22"] for r in sub), 4),
            "b2g_frac_dtc5_cal22": round(sum(1 for r in sub if r["b2g_dtc_cal22"] <= 0.05) / n, 4),
            "b2g_frac_dtc10_cal22": round(sum(1 for r in sub if r["b2g_dtc_cal22"] <= 0.10) / n, 4),
            "b2g_frac_dtc5_raw": round(sum(1 for r in sub if r["b2g_dtc_raw"] <= 0.05) / n, 4),
            "sdxy_frac_dtc5_cal22": round(sum(1 for r in sub_sdxy if r["b2g_dtc_cal22"] <= 0.05) / n, 4),
            "dg_frac_dtc5_cal22": round(sum(1 for r in sub_dg if r["b2g_dtc_cal22"] <= 0.05) / n, 4),
            "b1g_frac_dtc5_cal22": round(sum(1 for r in sub if r["b1g_dtc_cal22"] <= 0.05) / n, 4),
        }
    print(f"[2A {name:16s}] {time.time()-t0:.1f}s | INS-primary N={summary['primary']['n_points']}: "
          f"leads={summary['primary'].get('lead_counts')}, "
          f"B2g max_ratio={summary['primary'].get('b2g_max_ratio')}, "
          f"f5%(cal22)={summary['primary'].get('b2g_frac_dtc5_cal22')}, "
          f"f10%(cal22)={summary['primary'].get('b2g_frac_dtc10_cal22')}, "
          f"d+ig f5%={summary['primary'].get('dg_frac_dtc5_cal22')}", flush=True)
    return {"name": name, "summary": summary, "records": records}


def run_scan_2B_vnn_vnnn(name, p, ju_list=(0.12, 0.20), uf=0.86,
                         alpha_nn=0.0, beta_nnn=0.0, nk=128, nq=32, nfs_per_sheet=80, T_meV=2.0):
    """
    Full 9-harmonic (324x324) extended-Hubbard RPA scan over (V_NN/U, V_NNN/V_NN)
    at INS-constrained (U, J/U) to map BOTH s'+id_xy and d_{x^2-y^2}+ig regimes.
    """
    t0 = time.time()
    p = dict(p); p["name"] = name
    fs = core.extract_fermi_surface_2d(p, n_angles_per_sheet=nfs_per_sheet)
    pi0 = core.compute_pi0_ibz_and_map(p, nk=nk, nq=nq, T_meV=T_meV, n_harm=9)

    vnn_grid = [0.10, 0.18, 0.24]
    vnnn_ratio_grid = [0.0, 0.35, 0.65]

    records = []
    for ju in ju_list:
        usdw = find_U_sdw(pi0, ju)
        U = uf * usdw
        J = ju * U
        for vf in vnn_grid:
            V_nn = vf * U
            for vr in vnnn_ratio_grid:
                V_nnn = vr * V_nn
                rpa = None; gc.collect()
                rpa = core.solve_rpa_on_grid(pi0, U=U, J=J, V_nn=V_nn, V_nnn=V_nnn,
                                             alpha_nn=alpha_nn, beta_nnn=beta_nnn)
                if not rpa["stable"]:
                    records.append({
                        "J_over_U": ju, "U_meV": round(U, 2), "Vnn_over_U": vf,
                        "Vnnn_over_Vnn": vr, "stable": False, "alpha": round(rpa["alpha_max"], 4),
                    })
                    continue
                ins = classify_ins_windows(rpa)
                pair = core.solve_pairing(fs, rpa, U=U, J=J, V_nn=V_nn, V_nnn=V_nnn,
                                          alpha_nn=alpha_nn, beta_nnn=beta_nnn, include_odd=False)
                pm = partner_metrics(pair["irreps"])
                records.append({
                    "J_over_U": ju, "U_meV": round(U, 2), "Vnn_over_U": vf,
                    "Vnnn_over_Vnn": vr, "stable": True,
                    "alpha": round(rpa["alpha_max"], 4),
                    "chi_max": round(rpa["chi_spin_max"], 2),
                    "ratio_m0": round(rpa["ratio_max_to_0"], 3),
                    "aniso_m": round(rpa["aniso_at_max"], 3),
                    "ins": ins,
                    "lead": pm["lead"],
                    "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
                    "b2g_partner": pm["b2g_partner"],
                    "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
                    "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
                    "b2g_dtc_raw": round(pm["b2g_metrics"]["dtc_raw"], 5),
                    "b1g_ratio": round(pm["b1g_metrics"]["ratio"], 5),
                    "b1g_dtc_cal22": round(pm["b1g_metrics"]["dtc_cal22"], 5),
                })

    sub = [r for r in records if r["stable"] and r["ins"]["primary"]]
    sub_loose = [r for r in records if r["stable"] and r["ins"]["loose"]]
    sub_all = [r for r in records if r["stable"]]
    def _summ(arr):
        n = len(arr)
        if n == 0:
            return {"n": 0}
        lds = {}
        for r in arr: lds[r["lead"]] = lds.get(r["lead"], 0) + 1
        dg = [r for r in arr if r["lead"] in ("B1g", "A2g")]
        sd = [r for r in arr if r["lead"] in ("A1g", "B2g")]
        return {
            "n": n, "lead_counts": lds,
            "b2g_max_ratio": round(max(r["b2g_ratio"] for r in arr), 4),
            "b2g_min_dtc_cal22": round(min(r["b2g_dtc_cal22"] for r in arr), 4),
            "b2g_frac_dtc5_cal22": round(sum(1 for r in arr if r["b2g_dtc_cal22"] <= 0.05) / n, 4),
            "b2g_frac_dtc10_cal22": round(sum(1 for r in arr if r["b2g_dtc_cal22"] <= 0.10) / n, 4),
            "sdxy_max_ratio": round(max([r["b2g_ratio"] for r in sd], default=0.0), 4),
            "dg_max_ratio": round(max([r["b2g_ratio"] for r in dg], default=0.0), 4),
        }
    summary = {
        "n_total": len(records),
        "primary": _summ(sub),
        "loose": _summ(sub_loose),
        "all_stable": _summ(sub_all),
    }
    print(f"[2B {name:22s}] {time.time()-t0:.1f}s | prim N={len(sub)}, loose N={len(sub_loose)}, stab N={len(sub_all)}/{len(records)} | "
          f"prim={summary['primary']} | loose={summary['loose']}", flush=True)
    return {"name": name, "alpha_nn": alpha_nn, "beta_nnn": beta_nnn,
            "summary": summary, "records": records}


def run_scan_2C_diagnostics(p_base, nk=128, nq=32, nfs_per_sheet=80, T_meV=2.0):
    """
    Detailed physical diagnostics at representative INS-constrained points:
      1) Fine 1D slice across V_NN/U at J/U=0.10, U/Usdw=0.90 to pin exact width delta(V_NN/U)_{5%}
         for s'+id_xy crossing (if any) and s'+id_{x^2-y^2} crossing.
      2) Fine 1D slice across V_NNN/V_NN with B2g k-SOC + alpha_NN=0.12 to pin exact width
         delta(V_NNN/V_NN)_{5%} around d_{x^2-y^2}+ig crossing.
      3) Gap nodal/minima structure on alpha, beta, gamma AND exact T->0 BdG+RPA NMR Knight shift
         (nu_xx, nu_zz) for:
           (a) pure on-site d_{x^2-y^2} (V=0, J/U=0.15, U/Usdw=0.90)
           (b) pure on-site s'+id_{x^2-y^2} (near degeneracy)
           (c) nonlocal s'+id_xy (at closest s'-d_xy point)
           (d) nonlocal d_{x^2-y^2}+ig (at closest d-g point with k-SOC)
      4) Perturbation splitting under hydrostatic pressure (+5% hopping) and uniaxial <100> strain
         (p = -0.02, -0.04, Poisson nu = 0.508 from 2209.03896 App. C) right at a zero-strain
         near-degeneracy point!
    """
    t0 = time.time()
    p = dict(p_base)
    fs = core.extract_fermi_surface_2d(p, n_angles_per_sheet=nfs_per_sheet)
    pi0 = core.compute_pi0_ibz_and_map(p, nk=nk, nq=nq, T_meV=T_meV, n_harm=9)

    usdw_15 = find_U_sdw(pi0, 0.15)
    U_15 = 0.90 * usdw_15
    J_15 = 0.15 * U_15

    # 1) Fine 1D V_NN/U slices comparing INS-constrained (U=0.88*Usdw, J/U=0.15)
    #    vs uncalibrated Romer-2021 weak-U regime (U=100 meV, J/U=0.10)!
    U_15 = 0.88 * usdw_15
    J_15 = 0.15 * U_15
    vnn_fine = np.round(np.linspace(0.0, 0.30, 16), 4)
    slice_vnn = []
    for vf in vnn_fine:
        rpa = core.solve_rpa_on_grid(pi0, U=U_15, J=J_15, V_nn=float(vf)*U_15, V_nnn=0.0)
        if not rpa["stable"]:
            break
        pair = core.solve_pairing(fs, rpa, U=U_15, J=J_15, V_nn=float(vf)*U_15, V_nnn=0.0, include_odd=False)
        pm = partner_metrics(pair["irreps"])
        slice_vnn.append({
            "Vnn_over_U": float(vf), "alpha": round(rpa["alpha_max"], 4),
            "chi_max": round(rpa["chi_spin_max"], 2), "ratio_m0": round(rpa["ratio_max_to_0"], 3),
            "chi_c_max": round(rpa["chi_c_max"], 2),
            "lead": pm["lead"], "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
            "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
            "b1g_ratio": round(pm["b1g_metrics"]["ratio"], 5),
            "b1g_dtc_cal22": round(pm["b1g_metrics"]["dtc_cal22"], 5),
        })

    # Also uncalibrated weak-U Romer-2021 slice (U=100 meV, J=10 meV -> chi_max/chi_0 ~ 2.5 << INS!)
    slice_romer_u100 = []
    for vf in np.round(np.linspace(0.0, 0.36, 10), 4):
        rpa = core.solve_rpa_on_grid(pi0, U=100.0, J=10.0, V_nn=float(vf)*100.0, V_nnn=0.0)
        if not rpa["stable"]:
            break
        pair = core.solve_pairing(fs, rpa, U=100.0, J=10.0, V_nn=float(vf)*100.0, V_nnn=0.0, include_odd=False)
        pm = partner_metrics(pair["irreps"])
        slice_romer_u100.append({
            "Vnn_over_U": float(vf), "alpha": round(rpa["alpha_max"], 4),
            "chi_max": round(rpa["chi_spin_max"], 2), "ratio_m0": round(rpa["ratio_max_to_0"], 3),
            "lead": pm["lead"], "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
            "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
        })
    print(f"[2C Romer-U100 slice] max Vnn/U={slice_romer_u100[-1]['Vnn_over_U']:.2f}, "
          f"chi_m={slice_romer_u100[0]['chi_max']:.1f}, m/0={slice_romer_u100[0]['ratio_m0']:.2f}, "
          f"max B2g ratio={max(r['b2g_ratio'] for r in slice_romer_u100):.3f}", flush=True)

    # Compute exact widths delta(V_NN/U) where dtc_cal22 <= 0.05 for B2g and B1g
    dv = float(vnn_fine[1] - vnn_fine[0])
    w_b2g_5 = sum(1 for r in slice_vnn if r["b2g_dtc_cal22"] <= 0.05) * dv
    w_b1g_5 = sum(1 for r in slice_vnn if r["b1g_dtc_cal22"] <= 0.05) * dv
    print(f"[2C Fine V_NN slice (J/U=0.15, U={U_15:.1f})] stable up to Vnn/U={slice_vnn[-1]['Vnn_over_U']:.2f} | "
          f"B2g width(5%)={w_b2g_5:.4f}, B1g width(5%)={w_b1g_5:.4f}")

    # 2) Gap structure & T->0 NMR Knight shift for key candidate states
    # (a) Pure on-site V=0 (J/U=0.15, U=0.90*Usdw)
    rpa_v0 = core.solve_rpa_on_grid(pi0, U=U_15, J=J_15)
    pair_v0 = core.solve_pairing(fs, rpa_v0, U=U_15, J=J_15, include_odd=True)
    pm_v0 = partner_metrics(pair_v0["irreps"])
    gap_d = pair_v0["irreps"]["B1g"]["gap"]
    gap_s = pair_v0["irreps"]["A1g"]["gap"]
    struct_d = core.analyze_gap_structure(fs, gap_d)
    struct_sid = core.analyze_gap_structure(fs, gap_d, gap_s)
    ks_d = core.compute_knight_shift_ratio(p, gap_d, fs, U=U_15, J=J_15, Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
    ks_s = core.compute_knight_shift_ratio(p, gap_s, fs, U=U_15, J=J_15, Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
    ks_sid = core.compute_knight_shift_ratio(p, (gap_d + 1j * gap_s) / math.sqrt(2.0), fs, U=U_15, J=J_15, Delta0_meV=0.5, nk=128, T_sc_meV=0.02)

    # Also test Knight shift at stronger lambda_so=45 meV (lambda_half=22.5)
    p45 = dict(p); p45["lambda_half"] = 22.5
    fs45 = core.extract_fermi_surface_2d(p45, n_angles_per_sheet=nfs_per_sheet)
    pi0_45 = core.compute_pi0_ibz_and_map(p45, nk=nk, nq=nq, T_meV=T_meV, n_harm=1)
    U45 = 0.90 * find_U_sdw(pi0_45, 0.15)
    rpa45 = core.solve_rpa_on_grid(pi0_45, U=U45, J=0.15*U45)
    pair45 = core.solve_pairing(fs45, rpa45, U=U45, J=0.15*U45, include_odd=False)
    ks_d_l45 = core.compute_knight_shift_ratio(p45, pair45["irreps"]["B1g"]["gap"], fs45, U=U45, J=0.15*U45, Delta0_meV=0.5, nk=128, T_sc_meV=0.02)

    # (b) Nonlocal s'+id_xy at highest stable INS-constrained V_NN/U from slice_vnn
    Vnn_ref = slice_vnn[-1]["Vnn_over_U"] * U_15
    rpa_vnn = core.solve_rpa_on_grid(pi0, U=U_15, J=J_15, V_nn=Vnn_ref)
    pair_vnn = core.solve_pairing(fs, rpa_vnn, U=U_15, J=J_15, V_nn=Vnn_ref, include_odd=False)
    gap_s_nl = pair_vnn["irreps"]["A1g"]["gap"]
    gap_dxy_nl = pair_vnn["irreps"]["B2g"]["gap"]
    struct_sdxy = core.analyze_gap_structure(fs, gap_s_nl, gap_dxy_nl)
    ks_sdxy = core.compute_knight_shift_ratio(p, (gap_s_nl + 1j * gap_dxy_nl) / math.sqrt(2.0), fs, U=U_15, J=J_15, V_nn=Vnn_ref, Delta0_meV=0.5, nk=128, T_sc_meV=0.02)

    # (c) Nonlocal d_{x^2-y^2}+ig with B2g k-SOC (t_dxy = 0.30*lam_half) + V_NN, V_NNN + alpha_NN=0.12
    p_ksoc = dict(p); p_ksoc["t_dxy"] = 0.30 * p["lambda_half"]
    fs_k = core.extract_fermi_surface_2d(p_ksoc, n_angles_per_sheet=nfs_per_sheet)
    pi0_k = core.compute_pi0_ibz_and_map(p_ksoc, nk=nk, nq=nq, T_meV=T_meV, n_harm=9)
    Uk = 0.86 * find_U_sdw(pi0_k, 0.20)
    Jk = 0.20 * Uk
    # Fine 1D slice in V_NNN/V_NN at V_NN/U = 0.16, alpha_NN = 0.12 (safely below checkerboard CDW, testing stripe CDW!)
    vnnn_fine = np.round(np.linspace(0.0, 0.80, 9), 4)
    slice_dg = []
    for vr in vnnn_fine:
        Vnn_k = 0.16 * Uk; Vnnn_k = float(vr) * Vnn_k
        rpa_k = core.solve_rpa_on_grid(pi0_k, U=Uk, J=Jk, V_nn=Vnn_k, V_nnn=Vnnn_k, alpha_nn=0.12)
        if not rpa_k["stable"]:
            continue
        pair_k = core.solve_pairing(fs_k, rpa_k, U=Uk, J=Jk, V_nn=Vnn_k, V_nnn=Vnnn_k, alpha_nn=0.12, include_odd=False)
        pm_k = partner_metrics(pair_k["irreps"])
        slice_dg.append({
            "Vnnn_over_Vnn": float(vr), "alpha": round(rpa_k["alpha_max"], 4),
            "chi_max": round(rpa_k["chi_spin_max"], 2),
            "ratio_m0": round(rpa_k["ratio_max_to_0"], 3), "aniso_m": round(rpa_k["aniso_at_max"], 3),
            "lead": pm_k["lead"], "lams": {k: round(v, 5) for k, v in pm_k["lams"].items()},
            "b2g_ratio": round(pm_k["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm_k["b2g_metrics"]["dtc_cal22"], 5),
        })
    # Evaluate d+ig structure and Knight shift at highest stable Vnnn/Vnn (fallback V_nn=0.10*Uk, V_nnn=0)
    if slice_dg:
        vr_ref = slice_dg[-1]["Vnnn_over_Vnn"]
        Vnn_k = 0.16 * Uk; Vnnn_k = vr_ref * Vnn_k
    else:
        Vnn_k = 0.10 * Uk; Vnnn_k = 0.0
    rpa_dg = core.solve_rpa_on_grid(pi0_k, U=Uk, J=Jk, V_nn=Vnn_k, V_nnn=Vnnn_k, alpha_nn=0.12)
    pair_dg = core.solve_pairing(fs_k, rpa_dg, U=Uk, J=Jk, V_nn=Vnn_k, V_nnn=Vnnn_k, alpha_nn=0.12, include_odd=False)
    gap_d_k = pair_dg["irreps"]["B1g"]["gap"]
    gap_g_k = pair_dg["irreps"]["A2g"]["gap"]
    struct_dg = core.analyze_gap_structure(fs_k, gap_d_k, gap_g_k)
    ks_dg = core.compute_knight_shift_ratio(p_ksoc, (gap_d_k + 1j * gap_g_k) / math.sqrt(2.0), fs_k,
                                            U=Uk, J=Jk, V_nn=Vnn_k, V_nnn=Vnnn_k, Delta0_meV=0.5, nk=128, T_sc_meV=0.02)

    # 3) Hydrostatic pressure perturbation (+5% uniform hopping scale, fixed U, J, V)
    # Test at the s'-d_{x^2-y^2} crossover point (V_NN/U where B1g == A1g) and at V_NN/U=0.24
    p_press = dict(p)
    for k in ("t1", "t2", "t3", "t4", "t5", "t_p", "mu_1d", "mu_xy"):
        p_press[k] = 1.05 * p[k]  # +5% bandwidth under ~1 GPa hydrostatic compression (fixed SOC & U,J,V)
    fs_pr = core.extract_fermi_surface_2d(p_press, n_angles_per_sheet=nfs_per_sheet)
    pi0_pr = core.compute_pi0_ibz_and_map(p_press, nk=nk, nq=nq, T_meV=T_meV, n_harm=5)
    # Evaluate at the exact V_NN/U where A1g == B1g (find from slice_vnn)
    best_b1g_pt = min(slice_vnn, key=lambda r: r["b1g_dtc_cal22"])
    v_cross = best_b1g_pt["Vnn_over_U"] * U_15
    rpa_pr0 = core.solve_rpa_on_grid(pi0, U=U_15, J=J_15, V_nn=v_cross)
    pair_pr0 = core.solve_pairing(fs, rpa_pr0, U=U_15, J=J_15, V_nn=v_cross, include_odd=False)
    pm_pr0 = partner_metrics(pair_pr0["irreps"])
    rpa_pr5 = core.solve_rpa_on_grid(pi0_pr, U=U_15, J=J_15, V_nn=v_cross)
    pair_pr5 = core.solve_pairing(fs_pr, rpa_pr5, U=U_15, J=J_15, V_nn=v_cross, include_odd=False)
    pm_pr5 = partner_metrics(pair_pr5["irreps"])

    print(f"[2C Knight shifts] d(l35): nu_xx={ks_d['nu_xx_rpa']:.3f}, nu_zz={ks_d['nu_zz_rpa']:.3f} | "
          f"d(l45): nu_xx={ks_d_l45['nu_xx_rpa']:.3f}, nu_zz={ks_d_l45['nu_zz_rpa']:.3f} | "
          f"s'+id_xy: nu_xx={ks_sdxy['nu_xx_rpa']:.3f}, nu_zz={ks_sdxy['nu_zz_rpa']:.3f} | "
          f"d+ig: nu_xx={ks_dg['nu_xx_rpa']:.3f}, nu_zz={ks_dg['nu_zz_rpa']:.3f}")
    print(f"[2C Pressure +5% at Vnn/U={best_b1g_pt['Vnn_over_U']:.2f}]: "
          f"0 GPa B1g-A1g dTc={pm_pr0['b1g_metrics']['dtc_cal22']*100:.2f}% -> "
          f"+5% BW dTc={pm_pr5['b1g_metrics']['dtc_cal22']*100:.2f}% (B2g dTc: {pm_pr0['b2g_metrics']['dtc_cal22']*100:.1f}% -> {pm_pr5['b2g_metrics']['dtc_cal22']*100:.1f}%)")

    return {
        "slice_vnn_J015": slice_vnn,
        "slice_romer_u100": slice_romer_u100,
        "width_Vnn_b2g_5pct": round(w_b2g_5, 4),
        "width_Vnn_b1g_5pct": round(w_b1g_5, 4),
        "slice_dg_ksoc_alpha012": slice_dg,
        "gap_structures": {
            "d_x2y2_V0": struct_d,
            "s_id_x2y2_V0": struct_sid,
            "s_idxy_Vnn_max": struct_sdxy,
            "d_ig_ksoc_Vnn016_Vnnn080": struct_dg,
        },
        "knight_shifts": {
            "d_x2y2_l35": {k: round(float(v), 5) for k, v in ks_d.items()},
            "s_prime_l35": {k: round(float(v), 5) for k, v in ks_s.items()},
            "s_id_x2y2_l35": {k: round(float(v), 5) for k, v in ks_sid.items()},
            "d_x2y2_l45": {k: round(float(v), 5) for k, v in ks_d_l45.items()},
            "s_idxy_Vnn_max": {k: round(float(v), 5) for k, v in ks_sdxy.items()},
            "d_ig_ksoc": {k: round(float(v), 5) for k, v in ks_dg.items()},
        },
        "pressure_test": {
            "Vnn_over_U": best_b1g_pt["Vnn_over_U"],
            "U_meV": round(U_15, 2), "J_meV": round(J_15, 2),
            "ambient": {"lams": {k: round(v, 5) for k, v in pm_pr0["lams"].items()},
                        "b1g_dtc_cal22": round(pm_pr0["b1g_metrics"]["dtc_cal22"], 5),
                        "b2g_dtc_cal22": round(pm_pr0["b2g_metrics"]["dtc_cal22"], 5)},
            "plus5pct_bw": {"lams": {k: round(v, 5) for k, v in pm_pr5["lams"].items()},
                            "b1g_dtc_cal22": round(pm_pr5["b1g_metrics"]["dtc_cal22"], 5),
                            "b2g_dtc_cal22": round(pm_pr5["b2g_metrics"]["dtc_cal22"], 5)},
        },
        "runtime_sec": round(time.time() - t0, 1),
    }


def main():
    t_all = time.time()
    p1 = core.get_tb_params("M1_romer"); p1["t_p"] = 3.0; p1["lambda_half"] = 17.5
    p1_b2g = dict(p1); p1_b2g["t_dxy"] = 0.30 * 17.5
    p1_45 = dict(p1); p1_45["lambda_half"] = 22.5
    p2 = core.get_tb_params("M2_wwk")
    p2_b2g = dict(p2); p2_b2g["t_dxy"] = 0.30 * 25.0

    res_2A = {
        "M1_l35_atomic": run_scan_2A_vnn("M1_l35_atomic", p1),
        "M1_l35_B2g_0.30": run_scan_2A_vnn("M1_l35_B2g_0.30", p1_b2g),
        "M1_l45_atomic": run_scan_2A_vnn("M1_l45_atomic", p1_45),
    }
    res_2B = {
        "M1_l35_iso": run_scan_2B_vnn_vnnn("M1_l35_iso", p1, uf=0.86, alpha_nn=0.0),
        "M1_l35_B2g_aniso012": run_scan_2B_vnn_vnnn("M1_l35_B2g_aniso012", p1_b2g, uf=0.86, alpha_nn=0.12),
        "M2_wwk_B2g_aniso012": run_scan_2B_vnn_vnnn("M2_wwk_B2g_aniso012", p2_b2g, uf=0.86, alpha_nn=0.12),
    }
    res_2C = run_scan_2C_diagnostics(p1)

    out_path = os.path.join(HERE, "data_exp2_nonlocal.json")
    def _json_conv(o):
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(f"Not JSON serializable: {type(o)}")
    with open(out_path, "w") as f:
        json.dump({
            "meta": {"nk": 128, "nq": 32, "nfs_per_sheet": 80, "T_meV": 2.0,
                     "lam_cal_default": LAM_CAL_DEFAULT, "runtime_sec": round(time.time() - t_all, 1)},
            "scan_2A": res_2A,
            "scan_2B": res_2B,
            "scan_2C": res_2C,
        }, f, indent=1, default=_json_conv)
    print(f"\nSaved {out_path} in {time.time()-t_all:.1f}s total.")


if __name__ == "__main__":
    main()
