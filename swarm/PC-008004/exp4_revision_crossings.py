#!/usr/bin/env python3
"""
Experiment 4 (PC-008004 revision):
Addresses both review points with reproducible high-resolution calculations:
  1. Complete analysis of B2g (d_xy)-led cases in M2_wwk_atomic (on-site, J/U=0.06..0.12)
     and M2_wwk_B2g_aniso012 (nonlocal): sheet-resolved nodes/weights, odd-parity ratios,
     and clean T->0 BdG+RPA NMR Knight shifts, plus fine on-site B2g k-SOC (t_dxy) sweep.
  2. Fine scans around the INS-primary B2g <-> A1g (s'+id_xy) crossing in
     M2_wwk_B2g_aniso012 (J/U=0.12, V_NN/U=0.10, V_NNN/V_NN in [0.35, 0.45]),
     exact 5% and 10% Tc near-degeneracy window widths (lambda_cal and raw eigenvalues),
     multi-parameter perturbation & +5% hydrostatic bandwidth splitting, N_FS convergence,
     isotropic (alpha_NN=0) check, INS-loose crossing at J/U=0.20, V_NN/U=0.18,
     CDW vs SDW instability mode classification for Scan 2B, and INS-matched-U
     (chi_max = 213 mu_B^2/eV) checkerboard CDW pinch-off verification.

Saves structured results to data_exp4_crossings.json.
"""
import os, sys, json, time, math, gc
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import sro_rpa_core as core
from exp1_onsite_scan import classify_ins_windows, partner_metrics, find_U_sdw, LAM_CAL_DEFAULT


def interp_window(xs, vals, thresh):
    """Find contiguous interval [x_lo, x_hi] where vals <= thresh using linear interpolation."""
    xs = np.asarray(xs, dtype=float)
    vals = np.asarray(vals, dtype=float)
    below = np.where(vals <= thresh)[0]
    if len(below) == 0:
        return None
    i0, i1 = int(below[0]), int(below[-1])
    if i0 > 0:
        f = (thresh - vals[i0 - 1]) / (vals[i0] - vals[i0 - 1])
        x_lo = xs[i0 - 1] + f * (xs[i0] - xs[i0 - 1])
    else:
        x_lo = xs[i0]
    if i1 < len(xs) - 1:
        f = (thresh - vals[i1]) / (vals[i1 + 1] - vals[i1])
        x_hi = xs[i1] + f * (xs[i1 + 1] - xs[i1])
    else:
        x_hi = xs[i1]
    return {"lo": round(float(x_lo), 5), "hi": round(float(x_hi), 5), "width": round(float(x_hi - x_lo), 5)}


def find_U_for_chi(pi0, ju, vnn_over_u, vnnn_over_vnn, alpha_nn, chi_target=213.0):
    """Binary search U so chi_spin_max == chi_target while stable; return None if pinched off."""
    lo, hi = 60.0, 220.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        r = core.solve_rpa_on_grid(pi0, U=mid, J=ju * mid, V_nn=vnn_over_u * mid,
                                   V_nnn=vnnn_over_vnn * vnn_over_u * mid,
                                   alpha_nn=alpha_nn, compute_T_full=False)
        if r["stable"]:
            lo = mid
        else:
            hi = mid
    U_crit = lo
    r_hi = core.solve_rpa_on_grid(pi0, U=hi, J=ju * hi, V_nn=vnn_over_u * hi,
                                  V_nnn=vnnn_over_vnn * vnn_over_u * hi,
                                  alpha_nn=alpha_nn, compute_T_full=False)
    instab_ch = r_hi.get("instab_channel", "unknown")
    instab_q = [round(q / math.pi, 4) for q in r_hi.get("Q_instab", (0.0, 0.0))]
    U_near = 0.992 * U_crit
    r_near = core.solve_rpa_on_grid(pi0, U=U_near, J=ju * U_near, V_nn=vnn_over_u * U_near,
                                    V_nnn=vnnn_over_vnn * vnn_over_u * U_near,
                                    alpha_nn=alpha_nn, compute_T_full=False)
    if not r_near["stable"] or r_near["chi_spin_max"] < chi_target:
        return None, round(U_crit, 3), instab_ch, instab_q, round(r_near["chi_spin_max"] if r_near["stable"] else -1.0, 2)
    a, b = 60.0, U_near
    for _ in range(15):
        mid = 0.5 * (a + b)
        r = core.solve_rpa_on_grid(pi0, U=mid, J=ju * mid, V_nn=vnn_over_u * mid,
                                   V_nnn=vnnn_over_vnn * vnn_over_u * mid,
                                   alpha_nn=alpha_nn, compute_T_full=False)
        if r["stable"] and r["chi_spin_max"] < chi_target:
            a = mid
        else:
            b = mid
    return round(0.5 * (a + b), 3), round(U_crit, 3), instab_ch, instab_q, chi_target


def main():
    t_all = time.time()
    out = {"meta": {"nk": 128, "nq": 32, "nfs_per_sheet": 80, "T_meV": 2.0, "lam_cal_default": LAM_CAL_DEFAULT}}

    # =========================================================================
    # PART 1: M2_wwk_atomic d_xy-led nodes, odd-parity, Knight shifts + on-site t_dxy sweep
    # =========================================================================
    print("=== PART 1: M2_wwk_atomic d_xy-led diagnostics & on-site t_dxy sweep ===", flush=True)
    p2 = core.get_tb_params("M2_wwk")
    fs2 = core.extract_fermi_surface_2d(p2, n_angles_per_sheet=80)
    pi0_2 = core.compute_pi0_ibz_and_map(p2, nk=128, nq=32, T_meV=2.0, n_harm=1)

    dxy_onsite = []
    for ju, uf, do_ks in [(0.06, 0.96, False), (0.08, 0.94, False), (0.10, 0.94, True),
                          (0.12, 0.94, True), (0.16, 0.94, True)]:
        usdw = find_U_sdw(pi0_2, ju)
        U = uf * usdw; J = ju * U
        rpa = core.solve_rpa_on_grid(pi0_2, U=U, J=J)
        ins = classify_ins_windows(rpa)
        pair = core.solve_pairing(fs2, rpa, U=U, J=J, include_odd=True)
        pm = partner_metrics(pair["irreps"])
        lead = pm["lead"]
        gstruct = core.analyze_gap_structure(fs2, pair["irreps"][lead]["gap"])
        entry = {
            "J_over_U": ju, "U_over_Usdw": uf, "U_meV": round(U, 3),
            "ins": ins, "alpha": round(rpa["alpha_max"], 4),
            "chi_max": round(rpa["chi_spin_max"], 2), "aniso_m": round(rpa["aniso_at_max"], 3),
            "lead": lead, "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
            "odd_top": round(pair["odd_top"], 5),
            "odd_over_lead": round(pair["odd_top"] / pm["lam1"], 4),
            "gap_structure": gstruct,
        }
        if do_ks:
            ks = core.compute_knight_shift_ratio(p2, pair["irreps"][lead]["gap"], fs2, U=U, J=J,
                                                 Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
            entry["knight_shift"] = {k: round(float(v), 5) for k, v in ks.items()}
        dxy_onsite.append(entry)
        print(f"  M2_wwk_atomic J/U={ju:.2f}: lead={lead} odd/lead={entry['odd_over_lead']:.4f} "
              f"KS_xx={entry.get('knight_shift',{}).get('nu_xx_rpa')} KS_zz={entry.get('knight_shift',{}).get('nu_zz_rpa')}", flush=True)
    del pi0_2; gc.collect()

    # Fine on-site B2g k-SOC (t_dxy/lam_half) sweep at J/U=0.10
    tdxy_sweep = []
    for tf in [0.16, 0.18, 0.19, 0.195, 0.20, 0.205, 0.21, 0.22]:
        pt = dict(p2); pt["t_dxy"] = tf * 25.0
        fst = core.extract_fermi_surface_2d(pt, n_angles_per_sheet=80)
        pi0_t = core.compute_pi0_ibz_and_map(pt, nk=128, nq=32, T_meV=2.0, n_harm=1)
        usdw = find_U_sdw(pi0_t, 0.10)
        for uf in [0.92, 0.94]:
            U = uf * usdw; J = 0.10 * U
            rpa = core.solve_rpa_on_grid(pi0_t, U=U, J=J)
            ins = classify_ins_windows(rpa)
            pair = core.solve_pairing(fst, rpa, U=U, J=J, include_odd=False)
            pm = partner_metrics(pair["irreps"])
            tdxy_sweep.append({
                "t_dxy_over_lam": tf, "J_over_U": 0.10, "U_over_Usdw": uf, "U_meV": round(U, 3),
                "ins": ins, "chi_max": round(rpa["chi_spin_max"], 2),
                "ratio_m0": round(rpa["ratio_max_to_0"], 3), "aniso_m": round(rpa["aniso_at_max"], 3),
                "lead": pm["lead"], "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
                "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
                "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
                "b2g_dtc_raw": round(pm["b2g_metrics"]["dtc_raw"], 5),
            })
        del pi0_t; gc.collect()
    sub92 = [r for r in tdxy_sweep if r["U_over_Usdw"] == 0.92]
    sub94 = [r for r in tdxy_sweep if r["U_over_Usdw"] == 0.94]
    w_tdxy_92 = interp_window([r["t_dxy_over_lam"] for r in sub92], [r["b2g_dtc_cal22"] for r in sub92], 0.05)
    w_tdxy_94 = interp_window([r["t_dxy_over_lam"] for r in sub94], [r["b2g_dtc_cal22"] for r in sub94], 0.05)
    print(f"  On-site M2_wwk t_dxy/lam_half 5% window (J/U=0.10): uf=0.92 -> {w_tdxy_92}, uf=0.94 -> {w_tdxy_94}", flush=True)
    out["part1_dxy_onsite"] = {
        "M2_wwk_atomic_points": dxy_onsite,
        "onsite_tdxy_sweep_J010": tdxy_sweep,
        "onsite_tdxy_5pct_window_uf092": w_tdxy_92,
        "onsite_tdxy_5pct_window_uf094": w_tdxy_94,
    }

    # =========================================================================
    # PART 2: Fine nonlocal crossings in M2_wwk_B2g_aniso012 + perturbations + Knight shifts
    # =========================================================================
    print(f"\n=== PART 2: Fine nonlocal crossing scans on M2_wwk_B2g_aniso012 (t={time.time()-t_all:.1f}s) ===", flush=True)
    p2_b2g = dict(p2); p2_b2g["t_dxy"] = 0.30 * 25.0
    fs_k = core.extract_fermi_surface_2d(p2_b2g, n_angles_per_sheet=80)
    pi0_k = core.compute_pi0_ibz_and_map(p2_b2g, nk=128, nq=32, T_meV=2.0, n_harm=9)
    usdw_12 = find_U_sdw(pi0_k, 0.12)
    U_12 = 0.86 * usdw_12; J_12 = 0.12 * U_12
    Vnn_10 = 0.10 * U_12

    # 2.1 Fine V_NNN/V_NN slice at J/U=0.12, V_NN/U=0.10 (exact reviewer crossing)
    vr_grid = [0.35, 0.37, 0.38, 0.386, 0.392, 0.40, 0.4025, 0.405, 0.412, 0.42, 0.43, 0.45]
    slice_12 = []
    rpa = None
    cross_gap_s = cross_gap_dxy = None
    for vr in vr_grid:
        rpa = None; gc.collect()
        rpa = core.solve_rpa_on_grid(pi0_k, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10, alpha_nn=0.12)
        ins = classify_ins_windows(rpa)
        do_odd = (abs(vr - 0.4025) < 1e-6)
        pair = core.solve_pairing(fs_k, rpa, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10,
                                  alpha_nn=0.12, include_odd=do_odd)
        pm = partner_metrics(pair["irreps"])
        rec = {
            "Vnnn_over_Vnn": vr, "Vnnn_over_U": round(vr * 0.10, 5),
            "alpha": round(rpa["alpha_max"], 5), "alpha_channel": rpa["alpha_channel"],
            "chi_max": round(rpa["chi_spin_max"], 2), "chi_c_max": round(rpa["chi_c_max"], 2),
            "ratio_m0": round(rpa["ratio_max_to_0"], 3), "aniso_m": round(rpa["aniso_at_max"], 3),
            "ins": ins, "lead": pm["lead"],
            "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
            "b2g_partner": pm["b2g_partner"],
            "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
            "b2g_dtc_cal15": round(pm["b2g_metrics"]["dtc_cal15"], 5),
            "b2g_dtc_cal25": round(pm["b2g_metrics"]["dtc_cal25"], 5),
            "b2g_dtc_raw": round(pm["b2g_metrics"]["dtc_raw"], 5),
        }
        if do_odd:
            rec["odd_top"] = round(pair["odd_top"], 5)
            rec["odd_over_lead"] = round(pair["odd_top"] / pm["lam1"], 4)
            cross_gap_s = pair["irreps"]["A1g"]["gap"]
            cross_gap_dxy = pair["irreps"]["B2g"]["gap"]
        slice_12.append(rec)
        print(f"  [2.1] vr={vr:6.4f}: a={rec['alpha']:.4f} prim={ins['primary']} lead={rec['lead']} "
              f"A1g={rec['lams']['A1g']:.5f} B2g={rec['lams']['B2g']:.5f} r={rec['b2g_ratio']:.5f} "
              f"dtc22={rec['b2g_dtc_cal22']*100:5.2f}% raw={rec['b2g_dtc_raw']*100:5.2f}%", flush=True)
    rpa = None; gc.collect()

    # Exact crossing point & window widths
    diffs = np.array([r["lams"]["A1g"] - r["lams"]["B2g"] for r in slice_12])
    vrs = np.array([r["Vnnn_over_Vnn"] for r in slice_12])
    ic = int(np.where(diffs[:-1] * diffs[1:] <= 0)[0][0])
    vr_cross = float(vrs[ic] - diffs[ic] * (vrs[ic + 1] - vrs[ic]) / (diffs[ic + 1] - diffs[ic]))
    windows_12 = {
        "vr_cross": round(vr_cross, 5),
        "Vnnn_over_U_cross": round(vr_cross * 0.10, 5),
        "dtc5_cal22": interp_window(vrs, [r["b2g_dtc_cal22"] for r in slice_12], 0.05),
        "dtc10_cal22": interp_window(vrs, [r["b2g_dtc_cal22"] for r in slice_12], 0.10),
        "dtc5_cal15": interp_window(vrs, [r["b2g_dtc_cal15"] for r in slice_12], 0.05),
        "dtc5_cal25": interp_window(vrs, [r["b2g_dtc_cal25"] for r in slice_12], 0.05),
        "dtc5_raw": interp_window(vrs, [r["b2g_dtc_raw"] for r in slice_12], 0.05),
        "dtc10_raw": interp_window(vrs, [r["b2g_dtc_raw"] for r in slice_12], 0.10),
    }
    print("  [2.1] Windows:", windows_12, flush=True)

    # Gap structure and Knight shifts at crossing (vr=0.4025) and pure B2g (vr=0)
    rpa_b2g0 = core.solve_rpa_on_grid(pi0_k, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.0, alpha_nn=0.12)
    pair_b2g0 = core.solve_pairing(fs_k, rpa_b2g0, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.0, alpha_nn=0.12, include_odd=False)
    gap_dxy_nl0 = pair_b2g0["irreps"]["B2g"]["gap"]
    del rpa_b2g0; gc.collect()
    struct_dxy_nl0 = core.analyze_gap_structure(fs_k, gap_dxy_nl0)
    struct_cross_sdxy = core.analyze_gap_structure(fs_k, cross_gap_s, cross_gap_dxy)
    struct_cross_dxy = core.analyze_gap_structure(fs_k, cross_gap_dxy)
    ks_dxy_nl0 = core.compute_knight_shift_ratio(p2_b2g, gap_dxy_nl0, fs_k, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.0,
                                                 Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
    ks_cross_sdxy = core.compute_knight_shift_ratio(p2_b2g, (cross_gap_s + 1j * cross_gap_dxy) / math.sqrt(2.0), fs_k,
                                                    U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.4025 * Vnn_10,
                                                    Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
    print(f"  [2.1 KS] B2g(vr=0): xx={ks_dxy_nl0['nu_xx_rpa']:.4f} zz={ks_dxy_nl0['nu_zz_rpa']:.4f} | "
          f"s'+id_xy(vr=0.4025): xx={ks_cross_sdxy['nu_xx_rpa']:.4f} zz={ks_cross_sdxy['nu_zz_rpa']:.4f}", flush=True)

    # 2.2 Perturbation, isotropic, V_NN-shift, J/U-shift, U-shift, and N_FS=480 checks at vr=0.4025
    print(f"\n  [2.2] Perturbation & convergence tests at crossing (t={time.time()-t_all:.1f}s)", flush=True)
    perts = {}
    def eval_pt_9h(label, pi0_use, fs_use, U_u, J_u, Vnn_u, Vnnn_u, a_nn):
        gc.collect()
        r_ = core.solve_rpa_on_grid(pi0_use, U=U_u, J=J_u, V_nn=Vnn_u, V_nnn=Vnnn_u, alpha_nn=a_nn)
        if not r_["stable"]:
            return {"stable": False, "alpha": round(r_["alpha_max"], 4), "instab_channel": r_.get("instab_channel")}
        ins_ = classify_ins_windows(r_)
        pr_ = core.solve_pairing(fs_use, r_, U=U_u, J=J_u, V_nn=Vnn_u, V_nnn=Vnnn_u, alpha_nn=a_nn, include_odd=False)
        pm_ = partner_metrics(pr_["irreps"])
        res_ = {
            "stable": True, "alpha": round(r_["alpha_max"], 5),
            "chi_max": round(r_["chi_spin_max"], 2), "ins": ins_,
            "lead": pm_["lead"], "lams": {k: round(v, 5) for k, v in pm_["lams"].items()},
            "b2g_partner": pm_["b2g_partner"], "b2g_ratio": round(pm_["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm_["b2g_metrics"]["dtc_cal22"], 5),
            "b2g_dtc_raw": round(pm_["b2g_metrics"]["dtc_raw"], 5),
        }
        del r_; gc.collect()
        print(f"    {label:28s}: prim={str(ins_['primary']):5s} lead={res_['lead']} r={res_['b2g_ratio']:.5f} "
              f"dtc22={res_['b2g_dtc_cal22']*100:5.2f}% raw={res_['b2g_dtc_raw']*100:5.2f}%", flush=True)
        return res_

    perts["Vnn_0.08_at_vr04025"] = eval_pt_9h("Vnn/U=0.08, vr=0.4025", pi0_k, fs_k, U_12, J_12, 0.08*U_12, 0.4025*0.08*U_12, 0.12)
    perts["Vnn_0.12_at_vr04025"] = eval_pt_9h("Vnn/U=0.12, vr=0.4025", pi0_k, fs_k, U_12, J_12, 0.12*U_12, 0.4025*0.12*U_12, 0.12)
    perts["JU_0.14_at_vr04025"] = eval_pt_9h("J/U=0.14, vr=0.4025", pi0_k, fs_k, U_12, 0.14*U_12, Vnn_10, 0.4025*Vnn_10, 0.12)
    perts["U_0.90Usdw_at_vr04025"] = eval_pt_9h("U=0.90*Usdw, vr=0.4025", pi0_k, fs_k, 0.90*usdw_12, 0.12*0.90*usdw_12, 0.10*0.90*usdw_12, 0.4025*0.10*0.90*usdw_12, 0.12)
    perts["iso_alpha0_at_vr04025"] = eval_pt_9h("alpha_nn=0, vr=0.4025", pi0_k, fs_k, U_12, J_12, Vnn_10, 0.4025*Vnn_10, 0.0)
    perts["iso_alpha0_at_vr035"] = eval_pt_9h("alpha_nn=0, vr=0.35", pi0_k, fs_k, U_12, J_12, Vnn_10, 0.35*Vnn_10, 0.0)
    fs_k480 = core.extract_fermi_surface_2d(p2_b2g, n_angles_per_sheet=160)
    perts["conv_NFS480_at_vr04025"] = eval_pt_9h("N_FS=480, vr=0.4025", pi0_k, fs_k480, U_12, J_12, Vnn_10, 0.4025*Vnn_10, 0.12)

    # 2.3 Second crossing in Scan 2B: J/U=0.20, V_NN/U=0.18 (INS-loose)
    print(f"\n  [2.3] INS-loose crossing at J/U=0.20, V_NN/U=0.18 (t={time.time()-t_all:.1f}s)", flush=True)
    usdw_20 = find_U_sdw(pi0_k, 0.20)
    U_20 = 0.86 * usdw_20; J_20 = 0.20 * U_20; Vnn_18 = 0.18 * U_20
    slice_20 = []
    for vr in [0.00, 0.05, 0.08, 0.10, 0.12, 0.15, 0.35]:
        res_ = eval_pt_9h(f"J/U=0.20 Vnn=0.18 vr={vr:.2f}", pi0_k, fs_k, U_20, J_20, Vnn_18, vr * Vnn_18, 0.12)
        res_["Vnnn_over_Vnn"] = vr
        slice_20.append(res_)
    vrs20 = np.array([r["Vnnn_over_Vnn"] for r in slice_20])
    d20 = np.array([r["lams"]["B2g"] - r["lams"]["A1g"] for r in slice_20])
    ic20 = int(np.where(d20[:-1] * d20[1:] <= 0)[0][0])
    vr_cross_20 = float(vrs20[ic20] - d20[ic20] * (vrs20[ic20 + 1] - vrs20[ic20]) / (d20[ic20 + 1] - d20[ic20]))
    windows_20 = {
        "vr_cross": round(vr_cross_20, 5),
        "dtc5_cal22": interp_window(vrs20, [r["b2g_dtc_cal22"] for r in slice_20], 0.05),
        "dtc10_cal22": interp_window(vrs20, [r["b2g_dtc_cal22"] for r in slice_20], 0.10),
        "dtc5_raw": interp_window(vrs20, [r["b2g_dtc_raw"] for r in slice_20], 0.05),
    }
    print("  [2.3] J/U=0.20 windows:", windows_20, flush=True)

    # Free pi0_k before computing +5% pressure Pi0
    del pi0_k; gc.collect()

    # 2.4 Hydrostatic pressure (+5% uniform bandwidth) right at M2_wwk_B2g_aniso012 crossing
    print(f"\n  [2.4] +5% hydrostatic bandwidth test at vr=0.4025 (t={time.time()-t_all:.1f}s)", flush=True)
    p2_pr = dict(p2_b2g)
    for k in ("t1", "t2", "t3", "t4", "t5", "t_p", "mu_1d", "mu_xy"):
        p2_pr[k] = 1.05 * p2_b2g[k]
    fs_pr = core.extract_fermi_surface_2d(p2_pr, n_angles_per_sheet=80)
    pi0_pr = core.compute_pi0_ibz_and_map(p2_pr, nk=128, nq=32, T_meV=2.0, n_harm=9)
    perts["plus5pct_bw_at_vr04025"] = eval_pt_9h("+5% BW, vr=0.4025", pi0_pr, fs_pr, U_12, J_12, Vnn_10, 0.4025*Vnn_10, 0.12)
    del pi0_pr; gc.collect()

    out["part2_nonlocal_crossings"] = {
        "M2_wwk_B2g_aniso012_J012_Vnn010": {
            "U_meV": round(U_12, 3), "J_meV": round(J_12, 3), "V_nn_meV": round(Vnn_10, 3),
            "slice": slice_12,
            "windows": windows_12,
            "gap_structure_B2g_vr0": struct_dxy_nl0,
            "gap_structure_B2g_vr04025": struct_cross_dxy,
            "gap_structure_sdxy_vr04025": struct_cross_sdxy,
            "knight_shift_B2g_vr0": {k: round(float(v), 5) for k, v in ks_dxy_nl0.items()},
            "knight_shift_sdxy_vr04025": {k: round(float(v), 5) for k, v in ks_cross_sdxy.items()},
            "perturbations": perts,
        },
        "M2_wwk_B2g_aniso012_J020_Vnn018": {
            "U_meV": round(U_20, 3), "J_meV": round(J_20, 3), "V_nn_meV": round(Vnn_18, 3),
            "slice": slice_20,
            "windows": windows_20,
        },
    }

    # =========================================================================
    # PART 3: Instability channel audit (CDW vs SDW) & INS-matched-U CDW pinch-off
    # =========================================================================
    print(f"\n=== PART 3: INS-matched-U (chi_max=213) CDW pinch-off at V_NNN=0 (t={time.time()-t_all:.1f}s) ===", flush=True)
    p1 = core.get_tb_params("M1_romer"); p1["t_p"] = 3.0; p1["lambda_half"] = 17.5
    ins_matched = {}
    for mname, pm_tb, a_nn, jus in [
        ("M1_l35_iso", p1, 0.0, [0.12, 0.15, 0.20]),
        ("M2_wwk_B2g_aniso012", p2_b2g, 0.12, [0.12, 0.20]),
    ]:
        fs_m = core.extract_fermi_surface_2d(pm_tb, n_angles_per_sheet=80)
        pi0_m = core.compute_pi0_ibz_and_map(pm_tb, nk=128, nq=32, T_meV=2.0, n_harm=5)
        rows = []
        for ju in jus:
            for vf in [0.00, 0.10, 0.18, 0.20, 0.22, 0.24, 0.26]:
                U_m, U_c, ich, iq, cmax = find_U_for_chi(pi0_m, ju, vf, 0.0, a_nn, chi_target=213.0)
                if U_m is None:
                    rows.append({"J_over_U": ju, "Vnn_over_U": vf, "pinched_off": True,
                                 "U_crit": U_c, "max_chi": cmax, "instab_channel": ich, "Q_instab_pi": iq})
                    print(f"  {mname} J/U={ju:.2f} Vnn/U={vf:.2f}: PINCHED OFF ({ich} at {iq}pi, max_chi={cmax})", flush=True)
                    break
                r_ = core.solve_rpa_on_grid(pi0_m, U=U_m, J=ju*U_m, V_nn=vf*U_m, V_nnn=0.0, alpha_nn=a_nn)
                ins_ = classify_ins_windows(r_)
                pr_ = core.solve_pairing(fs_m, r_, U=U_m, J=ju*U_m, V_nn=vf*U_m, V_nnn=0.0, alpha_nn=a_nn, include_odd=False)
                pm_ = partner_metrics(pr_["irreps"])
                rows.append({
                    "J_over_U": ju, "Vnn_over_U": vf, "pinched_off": False,
                    "U_meV": U_m, "U_crit": U_c, "crit_channel": ich,
                    "alpha": round(r_["alpha_max"], 4), "chi_max": round(r_["chi_spin_max"], 1),
                    "chi_c_max": round(r_["chi_c_max"], 1), "ins": ins_,
                    "lead": pm_["lead"], "lams": {k: round(v, 5) for k, v in pm_["lams"].items()},
                    "b2g_ratio": round(pm_["b2g_metrics"]["ratio"], 4),
                    "b2g_dtc_cal22": round(pm_["b2g_metrics"]["dtc_cal22"], 4),
                })
                del r_; gc.collect()
        ins_matched[mname] = rows
        del pi0_m; gc.collect()
    out["part3_ins_matched_cdw_pinchoff"] = ins_matched

    out["meta"]["runtime_sec"] = round(time.time() - t_all, 1)
    out_path = os.path.join(HERE, "data_exp4_crossings.json")
    def _jc(o):
        if isinstance(o, np.bool_): return bool(o)
        if isinstance(o, np.integer): return int(o)
        if isinstance(o, np.floating): return float(o)
        if isinstance(o, np.ndarray): return o.tolist()
        raise TypeError(str(type(o)))
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1, default=_jc)
    print(f"\nSaved {out_path} in {time.time()-t_all:.1f}s total.", flush=True)


if __name__ == "__main__":
    main()
