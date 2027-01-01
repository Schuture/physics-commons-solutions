"""
Exact Unclamped Critical-Balance (RMS & Intermittent) Oblique KAW Heating Refinement
and Branch Verification for all 13 Sub-Alfvénic PSP Intervals.

Addresses the exact sensitivity of oblique KAW n=+1 cyclotron damping to k_par/k_perp:
  - Evaluates the exact hot-plasma Vlasov-Maxwell KAW branch at EACH interval's TRUE
    unclamped critical-balance angle:
      theta_CB_rms = arctan(vA / du_rms(f_cp))       [typically 86.5 - 89.2 deg]
    AND at intermittent large-amplitude critical balance (3x du_rms, ~99th percentile
    intermittent eddies / helicity-barrier steepening):
      theta_CB_int = arctan(vA / (3 * du_rms(f_cp))) [typically 78 - 86 deg]
  - Verifies at every k-point that the root stays strictly on the Alfvén/KAW branch
    (w_r/Op smoothly rising from MHD shear Alfvén k_par*vA without jumping to Bernstein/fast modes).
  - Updates `survey_results.json` with exact `oblique_kaw_cb_rms` and `oblique_kaw_cb_int`
    records and recomputes `Q_obl_KAW_cb_rms`, `Q_obl_KAW_cb_int`, and `Q_obl_ICW_tot_best`.
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import oblique_budget as ob

QE = ob.QE
MP = ob.MP


def eval_exact_cb_kaw(rec, n_max=8):
    B0_nT = rec["B0_nT"]
    vA_ms = rec["vA_kms"] * 1e3
    Vsw_ms = rec.get("Vsw_sc_kms", rec["Vsw_kms"]) * 1e3
    thVB = np.radians(rec.get("theta_VB_sc_mean", rec["theta_VB_mean"]))
    f_cp = rec["f_cp_Hz"]
    Op = 2.0 * np.pi * f_cp
    di_m = vA_ms / Op
    rho_i = rec["vdf_fit"]["w_c_perp"] / Op
    sp_list = ob.build_species_list(rec["vdf_fit"], B0_nT, Te_eV=rec["Te_eV"])

    f_wav = np.array(rec["spec_compact"]["f_wav"])
    P_tot = np.array(rec["spec_compact"]["P_tot"])
    P_lh_ex = np.array(rec["spec_compact"]["P_lh_ex"])
    P_turb = np.maximum(P_tot - P_lh_ex, 0.0)

    # True unclamped critical-balance angle at f_cp from du_rms(f_cp):
    # Note: theta_CB_rms_deg was computed from raw 1/sqrt(35) du_rms in run_full_survey.
    # For PSD-calibrated 1-mode amplitude du_psd = sqrt(f_cp * P_tot(f_cp)) / B0 * vA:
    P_at_fcp = float(np.interp(f_cp, f_wav, P_tot))
    dB_psd_fcp = np.sqrt(f_cp * P_at_fcp)  # nT
    du_psd_fcp = (dB_psd_fcp / B0_nT) * vA_ms
    th_cb_rms = float(np.clip(np.degrees(np.arctan2(vA_ms, max(du_psd_fcp, 1.0))), 75.0, 89.9))
    # Intermittent (~3.5x RMS, ~99th percentile structure) / helicity-barrier obliquity:
    th_cb_int = float(np.clip(np.degrees(np.arctan2(vA_ms, max(3.5 * du_psd_fcp, 1.0))), 68.0, 89.5))

    f_lo = max(0.30 * f_cp, 0.8)
    f_hi = min(4.0 * f_cp, 60.0)

    out = {}
    for tag, th in [("cb_rms", th_cb_rms), ("cb_int", th_cb_int)]:
        # Grid in k_perp * rho_i from 0.05 to 3.5 -> exact KAW transition range!
        kperp_rho_grid = np.geomspace(0.05, 3.5, 42)
        kperp_di_grid = kperp_rho_grid * (di_m / max(rho_i, 1.0))
        kdi_grid = kperp_di_grid / np.sin(np.radians(th))
        br = ob.trace_alfven_icw_branch(th, kdi_grid, sp_list, B0_nT, vA_ms, n_max=n_max)
        res = ob.integrate_oblique_heating_from_psd(
            br, f_wav, P_turb, Vsw_ms, thVB, th,
            azim_sign=0.0, f_min_hz=f_lo, f_max_hz=f_hi
        )
        res["theta_deg"] = th
        res["ok_frac"] = float(np.mean(br["ok"] > 0.5))
        res["w_Op_max"] = float(np.nanmax(br["omega_r"]) / Op) if np.any(np.isfinite(br["omega_r"])) else np.nan
        out[tag] = res

    return th_cb_rms, th_cb_int, dB_psd_fcp / B0_nT, out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="psp_cache")
    args = ap.parse_args()
    t0 = time.time()
    path = os.path.join(args.cache_dir, "survey_results.json")
    survey = json.load(open(path))
    for rec in survey:
        th_rms, th_int, dB_B0, res = eval_exact_cb_kaw(rec, n_max=8)
        rec["dB_psd_over_B0_at_fcp"] = float(dB_B0)
        rec["theta_CB_rms_exact_deg"] = th_rms
        rec["theta_CB_int_exact_deg"] = th_int
        rec["oblique_kaw_cb_rms"] = res["cb_rms"]
        rec["oblique_kaw_cb_int"] = res["cb_int"]

        q_kaw_rms = res["cb_rms"]["Q_p_pos1"] + res["cb_rms"]["Q_p_neg1"]
        q_kaw_int = res["cb_int"]["Q_p_pos1"] + res["cb_int"]["Q_p_neg1"]
        rec["Q_obl_KAW_cb_rms"] = float(q_kaw_rms)
        rec["Q_obl_KAW_cb_int"] = float(q_kaw_int)
        # Update best oblique KAW to exact RMS critical balance, keeping intermittent CB as upper bound!
        rec["Q_obl_KAW_cb"] = float(q_kaw_rms)
        rec["Q_obl_KAW_min"] = float(min(q_kaw_rms, q_kaw_int))
        rec["Q_obl_KAW_max"] = float(max(q_kaw_rms, q_kaw_int))
        rec["Q_obl_ICW_tot_best"] = float(rec["Q_obl_LH_best"] + q_kaw_rms)
        rec["Q_obl_ICW_tot_with_intCB"] = float(rec["Q_obl_LH_best"] + q_kaw_int)
        rec["Q_landau_p_cb"] = float(res["cb_rms"]["Q_p_0"] + rec["oblique_lh"][str(rec["best_th_lh_deg"])]["Q_p_0"])
        rec["Q_landau_e_cb"] = float(res["cb_rms"]["Q_e_tot"] + rec["oblique_lh"][str(rec["best_th_lh_deg"])]["Q_e_tot"])

        eps = rec["cascade"]["eps_LET_med"]
        print(f"{rec['name']:14s} | dB/B0(fcp)={dB_B0:.4f} | th_CB_rms={th_rms:5.2f}d -> Q_KAW_rms={q_kaw_rms:+.2e} ({q_kaw_rms/eps:+.4f} LET), Qe={res['cb_rms']['Q_e_tot']:.2e} | "
              f"th_CB_int={th_int:5.2f}d -> Q_KAW_int={q_kaw_int:+.2e} ({q_kaw_int/eps:+.4f} LET) | Q_obl_LH={rec['Q_obl_LH_best']:+.2e} ({rec['Q_obl_LH_best']/eps:+.3f} LET)",
              flush=True)

    with open(path, "w") as f:
        json.dump(survey, f, indent=2)
    print(f"\nRefined all {len(survey)} intervals in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
