#!/usr/bin/env python3
"""
Experiment 4 (PC-008004 revision):
Reproducible high-resolution and Fermi-surface-converged calculations addressing:
  1. Complete analysis of B2g (d_xy)-led cases in M2_wwk_atomic (on-site, J/U=0.06..0.12)
     and M2_wwk_B2g_aniso012 (nonlocal): sheet-resolved nodes/weights, odd-parity ratios,
     and clean T->0 BdG+RPA NMR Knight shifts, plus N_FS-converged on-site B2g k-SOC
     (t_dxy/lambda_half) crossing & window audit (n_ang = 80..640, N_FS = 240..1920).
  2. N_FS-converged (n_ang = 480, N_FS = 1440; audited across n_ang = 48..640, N_FS = 144..1920,
     plus nk = 256 cross-check) fine scans around both nonlocal B2g <-> A1g (s'+id_xy)
     crossings in M2_wwk_B2g_aniso012:
       - Crossing 1 (INS-primary): J/U = 0.12, V_NN/U = 0.10
       - Crossing 2 (INS-loose):   J/U = 0.20, V_NN/U = 0.18
     Exact 5% and 10% Tc near-degeneracy window widths (lambda_cal and raw eigenvalues),
     multi-parameter perturbation & +5% hydrostatic bandwidth splittings right at the
     converged crossing, isotropic (alpha_NN = 0) check, and remaining discretization
     uncertainty quantification.
  3. INS-matched-U (chi_max = 213 mu_B^2/eV) checkerboard CDW pinch-off verification at V_NNN = 0.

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


def crossing_summary_from_series(xs, a1g_vals, b2g_vals, dtc_cal22, dtc_raw, dtc_cal15=None, dtc_cal25=None):
    """Compute linear-interpolated A1g <-> B2g crossing and 5%/10% Tc windows."""
    xs = np.asarray(xs, dtype=float)
    diffs = np.asarray(a1g_vals, dtype=float) - np.asarray(b2g_vals, dtype=float)
    ic = np.where(diffs[:-1] * diffs[1:] <= 0)[0]
    if len(ic) > 0:
        k = int(ic[0])
        xc = float(xs[k] - diffs[k] * (xs[k + 1] - xs[k]) / (diffs[k + 1] - diffs[k]))
    else:
        xc = float("nan")
    res = {
        "cross": round(xc, 5) if not math.isnan(xc) else None,
        "dtc5_cal22": interp_window(xs, dtc_cal22, 0.05),
        "dtc10_cal22": interp_window(xs, dtc_cal22, 0.10),
        "dtc5_raw": interp_window(xs, dtc_raw, 0.05),
        "dtc10_raw": interp_window(xs, dtc_raw, 0.10),
    }
    if dtc_cal15 is not None:
        res["dtc5_cal15"] = interp_window(xs, dtc_cal15, 0.05)
    if dtc_cal25 is not None:
        res["dtc5_cal25"] = interp_window(xs, dtc_cal25, 0.05)
    return res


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
    out = {
        "meta": {
            "nk": 128,
            "nq": 32,
            "nfs_per_sheet_converged": 480,
            "N_FS_converged": 1440,
            "nfs_per_sheet_atomic_ref": 80,
            "T_meV": 2.0,
            "lam_cal_default": LAM_CAL_DEFAULT,
        }
    }

    # =========================================================================
    # PART 1: M2_wwk_atomic d_xy-led diagnostics & N_FS-converged on-site t_dxy sweep
    # =========================================================================
    print("=== PART 1: M2_wwk_atomic d_xy-led diagnostics & converged on-site t_dxy sweep ===", flush=True)
    p2 = core.get_tb_params("M2_wwk")
    fs2_80 = core.extract_fermi_surface_2d(p2, n_angles_per_sheet=80)
    fs2_480 = core.extract_fermi_surface_2d(p2, n_angles_per_sheet=480)
    pi0_2 = core.compute_pi0_ibz_and_map(p2, nk=128, nq=32, T_meV=2.0, n_harm=1)

    dxy_onsite = []
    for ju, uf, do_ks in [(0.06, 0.96, False), (0.08, 0.94, False), (0.10, 0.94, True),
                          (0.12, 0.94, True), (0.16, 0.94, True)]:
        usdw = find_U_sdw(pi0_2, ju)
        U = uf * usdw; J = ju * U
        rpa = core.solve_rpa_on_grid(pi0_2, U=U, J=J)
        ins = classify_ins_windows(rpa)
        pair = core.solve_pairing(fs2_80, rpa, U=U, J=J, include_odd=True)
        pm = partner_metrics(pair["irreps"])
        pair_480 = core.solve_pairing(fs2_480, rpa, U=U, J=J, include_odd=False)
        pm_480 = partner_metrics(pair_480["irreps"])
        lead = pm["lead"]
        gstruct = core.analyze_gap_structure(fs2_80, pair["irreps"][lead]["gap"])
        entry = {
            "J_over_U": ju, "U_over_Usdw": uf, "U_meV": round(U, 3),
            "ins": ins, "alpha": round(rpa["alpha_max"], 4),
            "chi_max": round(rpa["chi_spin_max"], 2), "aniso_m": round(rpa["aniso_at_max"], 3),
            "lead": lead, "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
            "lead_nfs1440": pm_480["lead"],
            "lams_nfs1440": {k: round(v, 5) for k, v in pm_480["lams"].items()},
            "odd_top": round(pair["odd_top"], 5),
            "odd_over_lead": round(pair["odd_top"] / pm["lam1"], 4),
            "gap_structure": gstruct,
        }
        if do_ks:
            ks = core.compute_knight_shift_ratio(p2, pair["irreps"][lead]["gap"], fs2_80, U=U, J=J,
                                                 Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
            entry["knight_shift"] = {k: round(float(v), 5) for k, v in ks.items()}
        dxy_onsite.append(entry)
        print(f"  M2_wwk_atomic J/U={ju:.2f}: lead={lead} (N1440:{pm_480['lead']}) odd/lead={entry['odd_over_lead']:.4f} "
              f"KS_xx={entry.get('knight_shift',{}).get('nu_xx_rpa')} KS_zz={entry.get('knight_shift',{}).get('nu_zz_rpa')}", flush=True)
    del pi0_2; gc.collect()

    # Converged on-site B2g k-SOC (t_dxy/lam_half) sweep at J/U=0.10 (reusing pi0_t and FS across uf=0.92, 0.94)
    print(f"\n  On-site M2_wwk t_dxy/lam_half convergence sweep (t={time.time()-t_all:.1f}s)", flush=True)
    tfs = [0.16, 0.18, 0.19, 0.195, 0.20, 0.205, 0.21, 0.215, 0.22, 0.23]
    n_angs_on = [80, 160, 240, 320, 480, 640]
    tdxy_sweep_conv = []
    tdxy_by_uf_na = {uf: {na: [] for na in n_angs_on} for uf in (0.92, 0.94)}
    for tf in tfs:
        pt = dict(p2); pt["t_dxy"] = tf * 25.0
        pi0_t = core.compute_pi0_ibz_and_map(pt, nk=128, nq=32, T_meV=2.0, n_harm=1)
        usdw = find_U_sdw(pi0_t, 0.10)
        fs_t = {na: core.extract_fermi_surface_2d(pt, n_angles_per_sheet=na) for na in n_angs_on}
        for uf in (0.92, 0.94):
            U = uf * usdw; J = 0.10 * U
            rpa = core.solve_rpa_on_grid(pi0_t, U=U, J=J, only_2d_even=True)
            ins = classify_ins_windows(rpa)
            for na in n_angs_on:
                pair = core.solve_pairing(fs_t[na], rpa, U=U, J=J, include_odd=False)
                pm = partner_metrics(pair["irreps"])
                tdxy_by_uf_na[uf][na].append({
                    "tf": tf, "A1g": pm["lams"]["A1g"], "B2g": pm["lams"]["B2g"],
                    "dtc22": pm["b2g_metrics"]["dtc_cal22"], "dtc_raw": pm["b2g_metrics"]["dtc_raw"],
                })
                if na == 480:
                    tdxy_sweep_conv.append({
                        "t_dxy_over_lam": tf, "J_over_U": 0.10, "U_over_Usdw": uf, "U_meV": round(U, 3),
                        "N_FS": 3 * na, "ins": ins, "chi_max": round(rpa["chi_spin_max"], 2),
                        "ratio_m0": round(rpa["ratio_max_to_0"], 3), "aniso_m": round(rpa["aniso_at_max"], 3),
                        "lead": pm["lead"], "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
                        "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
                        "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
                        "b2g_dtc_raw": round(pm["b2g_metrics"]["dtc_raw"], 5),
                    })
            del rpa
        del pi0_t, fs_t; gc.collect()

    tdxy_conv_summary = {}
    for uf in (0.92, 0.94):
        key = f"uf_{uf:.2f}"
        tdxy_conv_summary[key] = {}
        for na in n_angs_on:
            arr = tdxy_by_uf_na[uf][na]
            tdxy_conv_summary[key][f"nfs_{3*na}"] = crossing_summary_from_series(
                [r["tf"] for r in arr], [r["A1g"] for r in arr], [r["B2g"] for r in arr],
                [r["dtc22"] for r in arr], [r["dtc_raw"] for r in arr]
            )
            cs = tdxy_conv_summary[key][f"nfs_{3*na}"]
            print(f"  [on-site t_dxy uf={uf:.2f}] N_FS={3*na:4d} ({na:3d}/sh): cross={cs['cross']} 5%cal={cs['dtc5_cal22']} 5%raw={cs['dtc5_raw']}", flush=True)

    out["part1_dxy_onsite"] = {
        "M2_wwk_atomic_points": dxy_onsite,
        "onsite_tdxy_sweep_J010_nfs1440": tdxy_sweep_conv,
        "onsite_tdxy_convergence": tdxy_conv_summary,
        "onsite_tdxy_5pct_window_uf092": tdxy_conv_summary["uf_0.92"]["nfs_1440"]["dtc5_cal22"],
        "onsite_tdxy_5pct_window_uf094": tdxy_conv_summary["uf_0.94"]["nfs_1440"]["dtc5_cal22"],
    }

    # =========================================================================
    # PART 2: N_FS-converged nonlocal crossings in M2_wwk_B2g_aniso012 + perturbations + KS
    # =========================================================================
    print(f"\n=== PART 2: Converged nonlocal crossing scans on M2_wwk_B2g_aniso012 (t={time.time()-t_all:.1f}s) ===", flush=True)
    p2_b2g = dict(p2); p2_b2g["t_dxy"] = 0.30 * 25.0
    n_angs_audit = [80, 160, 200, 240, 320, 400, 480, 640]
    fs_map = {na: core.extract_fermi_surface_2d(p2_b2g, n_angles_per_sheet=na) for na in n_angs_audit}
    fs_k480 = fs_map[480]
    fs_k80 = fs_map[80]
    pi0_k = core.compute_pi0_ibz_and_map(p2_b2g, nk=128, nq=32, T_meV=2.0, n_harm=9)
    usdw_12 = find_U_sdw(pi0_k, 0.12)
    U_12 = 0.86 * usdw_12; J_12 = 0.12 * U_12
    Vnn_10 = 0.10 * U_12

    # 2.1 Converged fine V_NNN/V_NN slice at J/U=0.12, V_NN/U=0.10 (N_FS = 1440, plus N_FS = 240..1920 audit)
    vr_grid = [0.35, 0.38, 0.4025, 0.412, 0.42, 0.43, 0.4303, 0.44, 0.447, 0.455, 0.47, 0.49]
    slice_12 = []
    slice_12_by_na = {na: [] for na in n_angs_audit}
    nfs_audit_vr04025 = []
    nfs_audit_vr04303 = []
    cross_gap_s = cross_gap_dxy = None

    for vr in vr_grid:
        gc.collect()
        is_cross = (abs(vr - 0.4303) < 1e-6)
        rpa = core.solve_rpa_on_grid(pi0_k, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10,
                                     alpha_nn=0.12, only_2d_even=(not is_cross))
        ins = classify_ins_windows(rpa)
        # Evaluate converged n_ang = 480 (N_FS = 1440)
        pair = core.solve_pairing(fs_k480, rpa, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10,
                                  alpha_nn=0.12, include_odd=False)
        pm = partner_metrics(pair["irreps"])
        rec = {
            "Vnnn_over_Vnn": vr, "Vnnn_over_U": round(vr * 0.10, 5),
            "N_FS": len(fs_k480["w"]),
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
        if is_cross:
            # Odd-parity check at N_FS=240 (fast) + gap eigenfunctions at converged N_FS=1440
            pair_odd = core.solve_pairing(fs_k80, rpa, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10,
                                          alpha_nn=0.12, include_odd=True)
            rec["odd_top_nfs240"] = round(pair_odd["odd_top"], 5)
            rec["odd_over_lead"] = round(pair_odd["odd_top"] / pm["lam1"], 4)
            cross_gap_s = pair["irreps"]["A1g"]["gap"]
            cross_gap_dxy = pair["irreps"]["B2g"]["gap"]
            # Full N_FS audit at vr = 0.4303 including 48, 64, 96, 120
            for na_a in [48, 64, 80, 96, 120, 160, 200, 240, 320, 400, 480, 640]:
                fs_a = fs_map[na_a] if na_a in fs_map else core.extract_fermi_surface_2d(p2_b2g, n_angles_per_sheet=na_a)
                pa = core.solve_pairing(fs_a, rpa, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10,
                                        alpha_nn=0.12, include_odd=False)
                pma = partner_metrics(pa["irreps"])
                nfs_audit_vr04303.append({
                    "n_angles_per_sheet": na_a, "N_FS": 3 * na_a,
                    "lead": pma["lead"], "lams": {k: round(v, 5) for k, v in pma["lams"].items()},
                    "B2g_over_A1g": round(pma["lams"]["B2g"] / pma["lams"]["A1g"], 5),
                    "b2g_ratio": round(pma["b2g_metrics"]["ratio"], 5),
                    "b2g_dtc_cal22": round(pma["b2g_metrics"]["dtc_cal22"], 5),
                    "b2g_dtc_raw": round(pma["b2g_metrics"]["dtc_raw"], 5),
                })

        # Multi-N_FS window convergence tracking
        for na in n_angs_audit:
            if na == 480:
                pma = pm
            else:
                pa = core.solve_pairing(fs_map[na], rpa, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=vr * Vnn_10,
                                        alpha_nn=0.12, include_odd=False)
                pma = partner_metrics(pa["irreps"])
            slice_12_by_na[na].append({
                "vr": vr, "A1g": pma["lams"]["A1g"], "B2g": pma["lams"]["B2g"],
                "dtc22": pma["b2g_metrics"]["dtc_cal22"], "dtc15": pma["b2g_metrics"]["dtc_cal15"],
                "dtc25": pma["b2g_metrics"]["dtc_cal25"], "dtc_raw": pma["b2g_metrics"]["dtc_raw"],
            })
            if abs(vr - 0.4025) < 1e-6:
                nfs_audit_vr04025.append({
                    "n_angles_per_sheet": na, "N_FS": 3 * na,
                    "lead": pma["lead"], "lams": {k: round(v, 5) for k, v in pma["lams"].items()},
                    "B2g_over_A1g": round(pma["lams"]["B2g"] / pma["lams"]["A1g"], 5),
                    "b2g_ratio": round(pma["b2g_metrics"]["ratio"], 5),
                    "b2g_dtc_cal22": round(pma["b2g_metrics"]["dtc_cal22"], 5),
                    "b2g_dtc_raw": round(pma["b2g_metrics"]["dtc_raw"], 5),
                })

        slice_12.append(rec)
        print(f"  [2.1 N1440] vr={vr:6.4f}: a={rec['alpha']:.5f} chi={rec['chi_max']:6.2f} prim={ins['primary']} "
              f"lead={rec['lead']} A1g={rec['lams']['A1g']:.5f} B2g={rec['lams']['B2g']:.5f} "
              f"r={rec['b2g_ratio']:.5f} dtc22={rec['b2g_dtc_cal22']*100:5.2f}% raw={rec['b2g_dtc_raw']*100:5.2f}%", flush=True)
        del rpa; gc.collect()

    windows_12_by_nfs = {}
    for na in n_angs_audit:
        arr = slice_12_by_na[na]
        w = crossing_summary_from_series(
            [r["vr"] for r in arr], [r["A1g"] for r in arr], [r["B2g"] for r in arr],
            [r["dtc22"] for r in arr], [r["dtc_raw"] for r in arr],
            [r["dtc15"] for r in arr], [r["dtc25"] for r in arr],
        )
        w["vr_cross"] = w.pop("cross")
        w["Vnnn_over_U_cross"] = round(w["vr_cross"] * 0.10, 5) if w["vr_cross"] is not None else None
        windows_12_by_nfs[f"nfs_{3*na}"] = w
        print(f"  [2.1 conv] N_FS={3*na:4d} ({na:3d}/sh): vr_cross={w['vr_cross']} 5%cal={w['dtc5_cal22']} 5%raw={w['dtc5_raw']}", flush=True)

    windows_12 = dict(windows_12_by_nfs["nfs_1440"])

    # Gap structure and Knight shifts at pure B2g (vr=0) and converged crossing (vr=0.4303)
    rpa_b2g0 = core.solve_rpa_on_grid(pi0_k, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.0, alpha_nn=0.12, only_2d_even=True)
    pair_b2g0 = core.solve_pairing(fs_k480, rpa_b2g0, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.0, alpha_nn=0.12, include_odd=False)
    gap_dxy_nl0 = pair_b2g0["irreps"]["B2g"]["gap"]
    del rpa_b2g0; gc.collect()
    struct_dxy_nl0 = core.analyze_gap_structure(fs_k480, gap_dxy_nl0)
    struct_cross_sdxy = core.analyze_gap_structure(fs_k480, cross_gap_s, cross_gap_dxy)
    struct_cross_dxy = core.analyze_gap_structure(fs_k480, cross_gap_dxy)
    ks_dxy_nl0 = core.compute_knight_shift_ratio(p2_b2g, gap_dxy_nl0, fs_k480, U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.0,
                                                 Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
    ks_cross_sdxy = core.compute_knight_shift_ratio(p2_b2g, (cross_gap_s + 1j * cross_gap_dxy) / math.sqrt(2.0), fs_k480,
                                                    U=U_12, J=J_12, V_nn=Vnn_10, V_nnn=0.4303 * Vnn_10,
                                                    Delta0_meV=0.5, nk=128, T_sc_meV=0.02)
    print(f"  [2.1 KS] B2g(vr=0): xx={ks_dxy_nl0['nu_xx_rpa']:.4f} zz={ks_dxy_nl0['nu_zz_rpa']:.4f} | "
          f"s'+id_xy(vr=0.4303): xx={ks_cross_sdxy['nu_xx_rpa']:.4f} zz={ks_cross_sdxy['nu_zz_rpa']:.4f}", flush=True)

    # 2.2 Perturbations RIGHT AT the converged crossing vr = 0.4303 (and converged N_FS = 1440)
    print(f"\n  [2.2] Converged perturbation tests at vr=0.4303, N_FS=1440 (t={time.time()-t_all:.1f}s)", flush=True)
    perts = {}
    def eval_pt_9h(label, pi0_use, fs_use, U_u, J_u, Vnn_u, Vnnn_u, a_nn):
        gc.collect()
        r_ = core.solve_rpa_on_grid(pi0_use, U=U_u, J=J_u, V_nn=Vnn_u, V_nnn=Vnnn_u,
                                    alpha_nn=a_nn, only_2d_even=True)
        if not r_["stable"]:
            return {"stable": False, "alpha": round(r_["alpha_max"], 4), "instab_channel": r_.get("instab_channel")}
        ins_ = classify_ins_windows(r_)
        pr_ = core.solve_pairing(fs_use, r_, U=U_u, J=J_u, V_nn=Vnn_u, V_nnn=Vnnn_u,
                                 alpha_nn=a_nn, include_odd=False)
        pm_ = partner_metrics(pr_["irreps"])
        res_ = {
            "stable": True, "N_FS": len(fs_use["w"]),
            "alpha": round(r_["alpha_max"], 5),
            "chi_max": round(r_["chi_spin_max"], 2),
            "chi_c_max": round(r_["chi_c_max"], 2),
            "ins": ins_,
            "lead": pm_["lead"], "lams": {k: round(v, 5) for k, v in pm_["lams"].items()},
            "b2g_partner": pm_["b2g_partner"], "b2g_ratio": round(pm_["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm_["b2g_metrics"]["dtc_cal22"], 5),
            "b2g_dtc_raw": round(pm_["b2g_metrics"]["dtc_raw"], 5),
        }
        del r_; gc.collect()
        print(f"    {label:30s}: a={res_['alpha']:.5f} chi={res_['chi_max']:6.2f} prim={str(ins_['primary']):5s} "
              f"lead={res_['lead']} A1g={res_['lams']['A1g']:.5f} B2g={res_['lams']['B2g']:.5f} "
              f"r={res_['b2g_ratio']:.5f} dtc22={res_['b2g_dtc_cal22']*100:5.2f}% raw={res_['b2g_dtc_raw']*100:5.2f}%", flush=True)
        return res_

    vr_c = 0.4303
    perts["Vnn_0.08_at_vr04303"] = eval_pt_9h("Vnn/U=0.08, vr=0.4303", pi0_k, fs_k480, U_12, J_12, 0.08*U_12, vr_c*0.08*U_12, 0.12)
    perts["Vnn_0.12_at_vr04303"] = eval_pt_9h("Vnn/U=0.12, vr=0.4303", pi0_k, fs_k480, U_12, J_12, 0.12*U_12, vr_c*0.12*U_12, 0.12)
    perts["JU_0.14_at_vr04303"] = eval_pt_9h("J/U=0.14, vr=0.4303", pi0_k, fs_k480, U_12, 0.14*U_12, Vnn_10, vr_c*Vnn_10, 0.12)
    perts["U_0.90Usdw_at_vr04303"] = eval_pt_9h("U=0.90*Usdw, vr=0.4303", pi0_k, fs_k480, 0.90*usdw_12, 0.12*0.90*usdw_12, 0.10*0.90*usdw_12, vr_c*0.10*0.90*usdw_12, 0.12)
    perts["iso_alpha0_at_vr04303"] = eval_pt_9h("alpha_nn=0, vr=0.4303", pi0_k, fs_k480, U_12, J_12, Vnn_10, vr_c*Vnn_10, 0.0)
    perts["iso_alpha0_at_vr037"] = eval_pt_9h("alpha_nn=0, vr=0.37", pi0_k, fs_k480, U_12, J_12, Vnn_10, 0.37*Vnn_10, 0.0)
    perts["conv_NFS1920_at_vr04303"] = eval_pt_9h("N_FS=1920, vr=0.4303", pi0_k, fs_map[640], U_12, J_12, Vnn_10, vr_c*Vnn_10, 0.12)

    # 2.3 Second crossing in Scan 2B: J/U=0.20, V_NN/U=0.18 (INS-loose), converged at N_FS=1440 (+ N_FS=240..1920 audit)
    print(f"\n  [2.3] Converged INS-loose crossing at J/U=0.20, V_NN/U=0.18 (t={time.time()-t_all:.1f}s)", flush=True)
    usdw_20 = find_U_sdw(pi0_k, 0.20)
    U_20 = 0.86 * usdw_20; J_20 = 0.20 * U_20; Vnn_18 = 0.18 * U_20
    vr2_grid = [0.00, 0.03, 0.05, 0.06, 0.0685, 0.08, 0.09, 0.113, 0.15]
    slice_20 = []
    slice_20_by_na = {na: [] for na in n_angs_audit}
    for vr in vr2_grid:
        gc.collect()
        r_ = core.solve_rpa_on_grid(pi0_k, U=U_20, J=J_20, V_nn=Vnn_18, V_nnn=vr * Vnn_18,
                                    alpha_nn=0.12, only_2d_even=True)
        ins_ = classify_ins_windows(r_)
        pr_ = core.solve_pairing(fs_k480, r_, U=U_20, J=J_20, V_nn=Vnn_18, V_nnn=vr * Vnn_18,
                                 alpha_nn=0.12, include_odd=False)
        pm_ = partner_metrics(pr_["irreps"])
        res_ = {
            "Vnnn_over_Vnn": vr, "Vnnn_over_U": round(vr * 0.18, 5),
            "N_FS": len(fs_k480["w"]),
            "stable": True, "alpha": round(r_["alpha_max"], 5),
            "chi_max": round(r_["chi_spin_max"], 2), "chi_c_max": round(r_["chi_c_max"], 2),
            "ins": ins_, "lead": pm_["lead"],
            "lams": {k: round(v, 5) for k, v in pm_["lams"].items()},
            "b2g_partner": pm_["b2g_partner"],
            "b2g_ratio": round(pm_["b2g_metrics"]["ratio"], 5),
            "b2g_dtc_cal22": round(pm_["b2g_metrics"]["dtc_cal22"], 5),
            "b2g_dtc_raw": round(pm_["b2g_metrics"]["dtc_raw"], 5),
        }
        slice_20.append(res_)
        for na in n_angs_audit:
            if na == 480:
                pma = pm_
            else:
                pa = core.solve_pairing(fs_map[na], r_, U=U_20, J=J_20, V_nn=Vnn_18, V_nnn=vr * Vnn_18,
                                        alpha_nn=0.12, include_odd=False)
                pma = partner_metrics(pa["irreps"])
            slice_20_by_na[na].append({
                "vr": vr, "A1g": pma["lams"]["A1g"], "B2g": pma["lams"]["B2g"],
                "dtc22": pma["b2g_metrics"]["dtc_cal22"], "dtc_raw": pma["b2g_metrics"]["dtc_raw"],
            })
        print(f"    [2.3 N1440] vr={vr:.4f}: a={res_['alpha']:.5f} chi={res_['chi_max']:6.2f} lead={res_['lead']} "
              f"A1g={res_['lams']['A1g']:.5f} B2g={res_['lams']['B2g']:.5f} r={res_['b2g_ratio']:.5f} "
              f"dtc22={res_['b2g_dtc_cal22']*100:5.2f}% raw={res_['b2g_dtc_raw']*100:5.2f}%", flush=True)
        del r_; gc.collect()

    windows_20_by_nfs = {}
    for na in n_angs_audit:
        arr = slice_20_by_na[na]
        w = crossing_summary_from_series(
            [r["vr"] for r in arr], [r["A1g"] for r in arr], [r["B2g"] for r in arr],
            [r["dtc22"] for r in arr], [r["dtc_raw"] for r in arr],
        )
        w["vr_cross"] = w.pop("cross")
        w["Vnnn_over_U_cross"] = round(w["vr_cross"] * 0.18, 5) if w["vr_cross"] is not None else None
        windows_20_by_nfs[f"nfs_{3*na}"] = w
        print(f"  [2.3 conv] N_FS={3*na:4d} ({na:3d}/sh): vr_cross={w['vr_cross']} 5%cal={w['dtc5_cal22']} 5%raw={w['dtc5_raw']}", flush=True)
    windows_20 = dict(windows_20_by_nfs["nfs_1440"])

    # Free pi0_k before computing +5% pressure Pi0 and nk=256 Pi0
    del pi0_k; gc.collect()

    # 2.4 Hydrostatic pressure (+5% uniform bandwidth) right at converged crossing vr = 0.4303 (N_FS = 1440)
    print(f"\n  [2.4] +5% hydrostatic bandwidth test at vr=0.4303, N_FS=1440 (t={time.time()-t_all:.1f}s)", flush=True)
    p2_pr = dict(p2_b2g)
    for k in ("t1", "t2", "t3", "t4", "t5", "t_p", "mu_1d", "mu_xy"):
        p2_pr[k] = 1.05 * p2_b2g[k]
    fs_pr480 = core.extract_fermi_surface_2d(p2_pr, n_angles_per_sheet=480)
    pi0_pr = core.compute_pi0_ibz_and_map(p2_pr, nk=128, nq=32, T_meV=2.0, n_harm=9)
    perts["plus5pct_bw_at_vr04303"] = eval_pt_9h("+5% BW, vr=0.4303", pi0_pr, fs_pr480, U_12, J_12, Vnn_10, vr_c*Vnn_10, 0.12)
    del pi0_pr, fs_pr480; gc.collect()

    # 2.5 BZ mesh nk = 256 convergence check at converged crossing vr = 0.4303 (N_FS = 1440)
    print(f"\n  [2.5] BZ mesh nk=256 check at vr=0.4303, N_FS=1440 (t={time.time()-t_all:.1f}s)", flush=True)
    pi0_256 = core.compute_pi0_ibz_and_map(p2_b2g, nk=256, nq=32, T_meV=2.0, n_harm=9)
    perts["conv_nk256_at_vr04303"] = eval_pt_9h("nk=256, N_FS=1440, vr=0.4303", pi0_256, fs_k480, U_12, J_12, Vnn_10, vr_c*Vnn_10, 0.12)
    del pi0_256; gc.collect()

    out["part2_nonlocal_crossings"] = {
        "M2_wwk_B2g_aniso012_J012_Vnn010": {
            "U_meV": round(U_12, 3), "J_meV": round(J_12, 3), "V_nn_meV": round(Vnn_10, 3),
            "N_FS": len(fs_k480["w"]),
            "slice": slice_12,
            "windows": windows_12,
            "windows_by_nfs": windows_12_by_nfs,
            "nfs_audit_vr04025": nfs_audit_vr04025,
            "nfs_audit_vr04303": nfs_audit_vr04303,
            "gap_structure_B2g_vr0": struct_dxy_nl0,
            "gap_structure_B2g_vr04303": struct_cross_dxy,
            "gap_structure_sdxy_vr04303": struct_cross_sdxy,
            "knight_shift_B2g_vr0": {k: round(float(v), 5) for k, v in ks_dxy_nl0.items()},
            "knight_shift_sdxy_vr04303": {k: round(float(v), 5) for k, v in ks_cross_sdxy.items()},
            "perturbations": perts,
        },
        "M2_wwk_B2g_aniso012_J020_Vnn018": {
            "U_meV": round(U_20, 3), "J_meV": round(J_20, 3), "V_nn_meV": round(Vnn_18, 3),
            "N_FS": len(fs_k480["w"]),
            "slice": slice_20,
            "windows": windows_20,
            "windows_by_nfs": windows_20_by_nfs,
        },
    }

    # =========================================================================
    # PART 3: INS-matched-U (chi_max=213) CDW pinch-off at V_NNN=0
    # =========================================================================
    print(f"\n=== PART 3: INS-matched-U (chi_max=213) CDW pinch-off at V_NNN=0 (t={time.time()-t_all:.1f}s) ===", flush=True)
    p1 = core.get_tb_params("M1_romer"); p1["t_p"] = 3.0; p1["lambda_half"] = 17.5
    ins_matched = {}
    for mname, pm_tb, a_nn, jus, na_use in [
        ("M1_l35_iso", p1, 0.0, [0.12, 0.15, 0.20], 80),
        ("M2_wwk_B2g_aniso012", p2_b2g, 0.12, [0.12, 0.20], 480),
    ]:
        fs_m = fs_k480 if (mname == "M2_wwk_B2g_aniso012") else core.extract_fermi_surface_2d(pm_tb, n_angles_per_sheet=na_use)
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
                r_ = core.solve_rpa_on_grid(pi0_m, U=U_m, J=ju*U_m, V_nn=vf*U_m, V_nnn=0.0,
                                            alpha_nn=a_nn, only_2d_even=True)
                ins_ = classify_ins_windows(r_)
                pr_ = core.solve_pairing(fs_m, r_, U=U_m, J=ju*U_m, V_nn=vf*U_m, V_nnn=0.0,
                                         alpha_nn=a_nn, include_odd=False)
                pm_ = partner_metrics(pr_["irreps"])
                rows.append({
                    "J_over_U": ju, "Vnn_over_U": vf, "pinched_off": False,
                    "N_FS": len(fs_m["w"]),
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
