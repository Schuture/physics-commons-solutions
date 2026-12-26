#!/usr/bin/env python3
"""
Experiment 1 (PC-008004): Purely on-site Hubbard-Kanamori (V_NN = V_NNN = 0)
pairing phase diagram and INS-constrained fine-tuning analysis across:
  - Atomic SOC (M1_l35: lambda_so=35 meV; M1_l45: lambda_so=45 meV)
  - Momentum-dependent SOC (B2g t_dxy/lam_half = 0.15, 0.30; B1g t_d/lam_half = 0.20)
  - Cross-check ARPES/dHvA models (M1_dhva, M2_wwk with t_dxy=0 and 0.30*eta)

Saves structured results to submission/PC-008004/data_exp1_onsite.json.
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

# Physical BCS calibration from Steffens PRL 2019 (Gamma_IC = 11.1 meV) and T_c = 1.5 K (0.1293 meV):
# lambda_cal = 1 / ln(1.13 * 11.1 / 0.1293) = 0.2185
LAM_CAL_DEFAULT = 1.0 / math.log(1.13 * 11.1 / 0.1293)
LAM_CAL_BAND = [0.15, LAM_CAL_DEFAULT, 0.25]


def classify_ins_windows(rpa):
    """
    Evaluate quantitative INS normal-state constraints from Steffens et al. (PRL 122, 047004, 2019)
    and Jenni et al. (PRB 103, 104511, 2021):
      Experimental anchors (T=1.6 K):
        Q_IC = (0.60, 0.60) pi, chi'_IC = 213 +- 10 mu_B^2/eV,
        chi'(0) = 28 (macro) - 41 (model) mu_B^2/eV -> ratio chi_IC/chi_0 in 5.2 - 7.6 (component 9.7),
        easy-axis anisotropy chi_zz/chi_xx > 1 at Q_IC (~1.5-2.0, NMR upper bound <= 3.0),
        no static SDW/CDW instability, no dominant X=(pi,0) or M=(pi,pi) peak.
    Returns dict of booleans for Tight, Primary, Loose, and StrictDiag INS windows.
    """
    if not rpa["stable"] or rpa["alpha_max"] >= 0.985:
        return {"tight": False, "primary": False, "loose": False, "strict_diag": False}

    qx, qy = rpa["Q_spin_max"]
    # Distance to (0.6*pi, 0.6*pi)
    d_ic = math.hypot(qx - 0.6 * math.pi, qy - 0.6 * math.pi) / math.pi
    # Also check whether Q_max is on the nesting complex (either diagonal IC or 1D nesting ridge Q_y in [0.45, 0.70]pi)
    on_diag_ic = (d_ic <= 0.15)
    on_nesting_complex = on_diag_ic or (0.45 * math.pi <= qy <= 0.70 * math.pi and qx >= 0.45 * math.pi)

    no_spurious = (rpa["ratio_X_to_max"] < 0.45 and rpa["ratio_M_to_max"] < 0.55 and rpa["ratio_max_to_0"] > 2.5)
    ratio = rpa["ratio_max_to_0"]
    chi_m = rpa["chi_spin_max"]
    aniso = max(rpa["aniso_at_max"], rpa["aniso_at_ic"])

    tight = (on_nesting_complex and no_spurious and
             5.0 <= ratio <= 10.0 and 160.0 <= chi_m <= 270.0 and 1.05 <= aniso <= 3.0)
    primary = (on_nesting_complex and no_spurious and
               4.0 <= ratio <= 12.0 and 120.0 <= chi_m <= 350.0 and 1.02 <= aniso <= 3.5)
    loose = (on_nesting_complex and no_spurious and
             3.0 <= ratio <= 18.0 and 80.0 <= chi_m <= 500.0)
    strict_diag = (primary and on_diag_ic and rpa["ratio_Q3_to_max"] < 0.85)
    return {"tight": tight, "primary": primary, "loose": loose, "strict_diag": strict_diag}


def partner_metrics(irrep_dict):
    """
    Given irrep_dict = {A1g, B1g, B2g, A2g -> {'lambda_1': ...}}, determine:
      - leading irrep & lambda_1
      - best symmetry-distinct partner whose product with leading transforms as B2g (c66 shear):
          A1g (s') <-> B2g (d_xy)
          B1g (d_{x^2-y^2}) <-> A2g (g)
      - best B1g-bilinear partner (Xia et al. 2612.26828):
          A1g (s') <-> B1g (d_{x^2-y^2})
          B2g (d_xy) <-> A2g (g)
      - overall second-highest distinct irrep
    Returns exact eigenvalue ratios AND true BCS Delta T_c / T_c (raw and calibrated).
    """
    lams = {k: float(irrep_dict[k]["lambda_1"]) for k in ("A1g", "B1g", "B2g", "A2g")}
    ranked = sorted(lams.items(), key=lambda kv: kv[1], reverse=True)
    lead_ir, lam1 = ranked[0]
    sec_ir, lam2_any = ranked[1]

    b2g_partner_map = {"A1g": "B2g", "B2g": "A1g", "B1g": "A2g", "A2g": "B1g"}
    b1g_partner_map = {"A1g": "B1g", "B1g": "A1g", "B2g": "A2g", "A2g": "B2g"}

    p_b2g = b2g_partner_map[lead_ir]
    p_b1g = b1g_partner_map[lead_ir]
    lam_b2g = lams[p_b2g]
    lam_b1g = lams[p_b1g]

    def dtc_bundle(l2):
        return {
            "ratio": l2 / lam1 if lam1 > 0 else 0.0,
            "dtc_raw": core.bcs_delta_tc_frac(lam1, l2, lam_cal=None),
            "dtc_cal22": core.bcs_delta_tc_frac(lam1, l2, lam_cal=LAM_CAL_DEFAULT),
            "dtc_cal15": core.bcs_delta_tc_frac(lam1, l2, lam_cal=0.15),
            "dtc_cal25": core.bcs_delta_tc_frac(lam1, l2, lam_cal=0.25),
        }

    return {
        "lams": lams,
        "lead": lead_ir,
        "lam1": lam1,
        "second_any": sec_ir,
        "any_metrics": dtc_bundle(lam2_any),
        "b2g_partner": p_b2g,
        "b2g_metrics": dtc_bundle(lam_b2g),
        "b1g_partner": p_b1g,
        "b1g_metrics": dtc_bundle(lam_b1g),
    }


def find_U_sdw(pi0_cache, j_over_u):
    """
    Exact closed-form Stoner instability U_SDW(J/U) at V_NN = V_NNN = 0:
    since U_PH(U, J/U) = U * U_PH(1, J/U) is strictly homogeneous of degree 1 in U,
      U_SDW(J/U) = 1 / max_{Q in IBZ} max Re eig(-Pi0(Q) * U_PH(1, J/U)).
    (100x faster than binary search and exact to machine precision!)
    """
    U_unit = core.build_U_PH_matrix(0.0, 0.0, U=1.0, J=float(j_over_u), n_harm=1)
    Pi0_ibz = pi0_cache["Pi0_ibz"]
    max_eig = 0.0
    for idx in range(Pi0_ibz.shape[0]):
        M = Pi0_ibz[idx, :36, :36] @ U_unit
        ev = np.linalg.eigvals(-M).real
        m = float(np.max(ev))
        if m > max_eig:
            max_eig = m
    return 1.0 / max_eig


def run_onsite_config(name, p, nk=128, nq=32, nfs_per_sheet=80, T_meV=2.0,
                      j_grid=None, u_frac_grid=None, check_odd=False):
    t0 = time.time()
    p = dict(p)
    p["name"] = name
    props = core.compute_fs_properties(p, nk=256)
    fs = core.extract_fermi_surface_2d(p, n_angles_per_sheet=nfs_per_sheet)
    pi0 = core.compute_pi0_ibz_and_map(p, nk=nk, nq=nq, T_meV=T_meV, n_harm=1)
    t_pi = time.time() - t0

    if j_grid is None:
        j_grid = np.round(np.linspace(0.0, 0.30, 16), 4)
    if u_frac_grid is None:
        u_frac_grid = np.round(np.linspace(0.68, 0.96, 15), 4)

    records = []
    u_sdw_curve = {}
    for ju in j_grid:
        usdw = find_U_sdw(pi0, float(ju))
        u_sdw_curve[str(ju)] = round(usdw, 3)
        for uf in u_frac_grid:
            U = float(uf) * usdw
            J = float(ju) * U
            rpa = core.solve_rpa_on_grid(pi0, U=U, J=J)
            if not rpa["stable"]:
                continue
            ins = classify_ins_windows(rpa)
            # Compute odd-parity check on 4 representative J/U values at U/Usdw=0.90
            do_odd = check_odd and (abs(uf - 0.90) < 0.011 and any(abs(ju - jt) < 0.005 for jt in (0.06, 0.14, 0.22, 0.28)))
            pair = core.solve_pairing(fs, rpa, U=U, J=J, include_odd=do_odd)
            pm = partner_metrics(pair["irreps"])
            records.append({
                "J_over_U": float(ju),
                "U_over_Usdw": float(uf),
                "U_meV": round(U, 3),
                "alpha": round(rpa["alpha_max"], 4),
                "Q_max_pi": [round(rpa["Q_spin_max"][0] / math.pi, 4),
                             round(rpa["Q_spin_max"][1] / math.pi, 4)],
                "chi_max": round(rpa["chi_spin_max"], 2),
                "chi_0": round(rpa["chi_0"], 2),
                "ratio_m0": round(rpa["ratio_max_to_0"], 3),
                "aniso_m": round(rpa["aniso_at_max"], 3),
                "aniso_0": round(rpa["aniso_at_0"], 3),
                "X_to_m": round(rpa["ratio_X_to_max"], 3),
                "Q3_to_m": round(rpa["ratio_Q3_to_max"], 3),
                "ins": ins,
                "lead": pm["lead"],
                "lams": {k: round(v, 5) for k, v in pm["lams"].items()},
                "odd_top": round(pair["odd_top"], 5) if pair["odd_top"] is not None else None,
                "b2g_partner": pm["b2g_partner"],
                "b2g_ratio": round(pm["b2g_metrics"]["ratio"], 5),
                "b2g_dtc_raw": round(pm["b2g_metrics"]["dtc_raw"], 5),
                "b2g_dtc_cal22": round(pm["b2g_metrics"]["dtc_cal22"], 5),
                "b2g_dtc_cal15": round(pm["b2g_metrics"]["dtc_cal15"], 5),
                "b2g_dtc_cal25": round(pm["b2g_metrics"]["dtc_cal25"], 5),
                "b1g_partner": pm["b1g_partner"],
                "b1g_ratio": round(pm["b1g_metrics"]["ratio"], 5),
                "b1g_dtc_raw": round(pm["b1g_metrics"]["dtc_raw"], 5),
                "b1g_dtc_cal22": round(pm["b1g_metrics"]["dtc_cal22"], 5),
                "b1g_dtc_cal15": round(pm["b1g_metrics"]["dtc_cal15"], 5),
                "b1g_dtc_cal25": round(pm["b1g_metrics"]["dtc_cal25"], 5),
            })

    # Summarize statistics across INS windows
    summary = {}
    for wname in ["tight", "primary", "loose", "strict_diag", "all_stable"]:
        sub = records if wname == "all_stable" else [r for r in records if r["ins"][wname]]
        n = len(sub)
        if n == 0:
            summary[wname] = {"n_points": 0}
            continue
        lead_counts = {}
        for r in sub:
            lead_counts[r["lead"]] = lead_counts.get(r["lead"], 0) + 1
        b2g_ratios = [r["b2g_ratio"] for r in sub]
        b1g_ratios = [r["b1g_ratio"] for r in sub]
        b2g_dtc22 = [r["b2g_dtc_cal22"] for r in sub]
        b1g_dtc22 = [r["b1g_dtc_cal22"] for r in sub]
        b2g_dtc_raw = [r["b2g_dtc_raw"] for r in sub]
        b1g_dtc_raw = [r["b1g_dtc_raw"] for r in sub]
        odd_checked = [r for r in sub if r["odd_top"] is not None]
        max_odd_ratio = max([r["odd_top"] / max(r["lams"][r["lead"]], 1e-9) for r in odd_checked], default=None)
        summary[wname] = {
            "n_points": n,
            "lead_counts": lead_counts,
            "b2g_max_ratio": round(max(b2g_ratios), 4),
            "b2g_med_ratio": round(float(np.median(b2g_ratios)), 4),
            "b2g_min_dtc_cal22": round(min(b2g_dtc22), 4),
            "b2g_frac_dtc5_cal22": round(sum(1 for x in b2g_dtc22 if x <= 0.05) / n, 4),
            "b2g_frac_dtc10_cal22": round(sum(1 for x in b2g_dtc22 if x <= 0.10) / n, 4),
            "b2g_frac_dtc5_raw": round(sum(1 for x in b2g_dtc_raw if x <= 0.05) / n, 4),
            "b1g_max_ratio": round(max(b1g_ratios), 4),
            "b1g_med_ratio": round(float(np.median(b1g_ratios)), 4),
            "b1g_min_dtc_cal22": round(min(b1g_dtc22), 4),
            "b1g_frac_dtc5_cal22": round(sum(1 for x in b1g_dtc22 if x <= 0.05) / n, 4),
            "b1g_frac_dtc10_cal22": round(sum(1 for x in b1g_dtc22 if x <= 0.10) / n, 4),
            "b1g_frac_dtc5_raw": round(sum(1 for x in b1g_dtc_raw if x <= 0.05) / n, 4),
            "max_odd_over_lead": round(max_odd_ratio, 4) if max_odd_ratio is not None else None,
        }

    elapsed = time.time() - t0
    print(f"[{name:16s}] Pi0={t_pi:.1f}s, total={elapsed:.1f}s | n={props['n_total']:.3f} DOS={props['dos_total_eV']:.1f}", flush=True)
    for wk in ["tight", "primary", "loose"]:
        s = summary[wk]
        if s["n_points"] == 0:
            print(f"   INS-{wk:7s}: 0 pts", flush=True)
        else:
            print(f"   INS-{wk:7s} (N={s['n_points']:3d}): lead={s['lead_counts']} | "
                  f"B2g max(l2/l1)={s['b2g_max_ratio']:.3f} min(dTc)={s['b2g_min_dtc_cal22']*100:.1f}% f5%={s['b2g_frac_dtc5_cal22']*100:.1f}% | "
                  f"B1g max(l2/l1)={s['b1g_max_ratio']:.3f} min(dTc)={s['b1g_min_dtc_cal22']*100:.1f}% f5%={s['b1g_frac_dtc5_cal22']*100:.1f}% | "
                  f"odd/lead<={s['max_odd_over_lead']}", flush=True)
    if check_odd:
        odd_pts = [(r["J_over_U"], r["lead"], r["lams"][r["lead"]], r["odd_top"]) for r in records if r["odd_top"] is not None]
        print("   odd-parity slices @ U/Usdw=0.90:", [(ju, ld, round(ov/max(lv,1e-9), 3)) for ju, ld, lv, ov in odd_pts], flush=True)

    return {
        "name": name,
        "params": p,
        "fs_props": {k: (v.tolist() if isinstance(v, np.ndarray) else float(v)) for k, v in props.items()},
        "U_sdw_curve": u_sdw_curve,
        "summary": summary,
        "records": records,
    }


def main():
    t_all = time.time()
    configs = []

    p1 = core.get_tb_params("M1_romer"); p1["t_p"] = 3.0; p1["lambda_half"] = 17.5
    configs.append(("M1_l35_atomic", p1))

    p1_45 = dict(p1); p1_45["lambda_half"] = 22.5
    configs.append(("M1_l45_atomic", p1_45))

    p1_b2g_15 = dict(p1); p1_b2g_15["t_dxy"] = 0.15 * 17.5
    configs.append(("M1_l35_B2g_0.15", p1_b2g_15))

    p1_b2g_30 = dict(p1); p1_b2g_30["t_dxy"] = 0.30 * 17.5
    configs.append(("M1_l35_B2g_0.30", p1_b2g_30))

    p1_b1g_20 = dict(p1); p1_b1g_20["t_d"] = 0.20 * 17.5
    configs.append(("M1_l35_B1g_0.20", p1_b1g_20))

    p_dhva = core.get_tb_params("M1_dhva")
    configs.append(("M1_dhva_atomic", p_dhva))

    p2 = core.get_tb_params("M2_wwk")
    configs.append(("M2_wwk_atomic", p2))

    p2_b2g = dict(p2); p2_b2g["t_dxy"] = 0.30 * 25.0
    configs.append(("M2_wwk_B2g_0.30", p2_b2g))

    results = {}
    odd_configs = {"M1_l35_atomic", "M1_l45_atomic", "M1_l35_B2g_0.30", "M2_wwk_atomic"}
    for name, p in configs:
        results[name] = run_onsite_config(name, p, nk=128, nq=32, nfs_per_sheet=80, T_meV=2.0,
                                          check_odd=(name in odd_configs))

    out_path = os.path.join(HERE, "data_exp1_onsite.json")
    # Save compact version (keep full records for M1_l35_atomic and summary + INS records for others)
    save_obj = {
        "meta": {
            "nk": 128, "nq": 32, "nfs_per_sheet": 80, "T_meV": 2.0,
            "lam_cal_default": LAM_CAL_DEFAULT,
            "runtime_sec": round(time.time() - t_all, 1),
        },
        "configs": {},
    }
    for name, res in results.items():
        save_obj["configs"][name] = {
            "params": res["params"],
            "fs_props": res["fs_props"],
            "U_sdw_curve": res["U_sdw_curve"],
            "summary": res["summary"],
            "ins_primary_records": [r for r in res["records"] if r["ins"]["primary"]],
            "all_records_count": len(res["records"]),
        }
    with open(out_path, "w") as f:
        json.dump(save_obj, f, indent=1)
    print(f"\nSaved {out_path} in {time.time()-t_all:.1f}s total.")


if __name__ == "__main__":
    main()
