#!/usr/bin/env python3
"""
Step 4 of reproduce_all.py: Compute benchmark comparisons (Bonn-Gatchina 2103.09680 Table 3
and published JPAC 2110.00027 models), nested-hierarchy monotonicity checks, bounded-marker
sensitivity deltas, and write submission/PC-002363/data/summary_benchmarks.json.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import brentq

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import M_PI0, M_JPSI, count_first_sheet_poles, eval_D_complex_cdd
from run_ablation import _make_model


def _conc(weights, labels=None):
    w = np.asarray(weights, dtype=np.float64)
    f = w / np.sum(w)
    hhi = float(np.sum(f * f))
    idx = int(np.argmax(f))
    return {
        "C_max": float(f[idx]),
        "HHI": hhi,
        "N_eff": float(1.0 / hhi),
        "dominant": labels[idx] if labels else idx,
        "shares": [round(float(x), 4) for x in f],
    }


def main():
    with open(os.path.join(DATA_DIR, "golden_benchmark_results.json")) as f:
        gb = json.load(f)
    with open(os.path.join(DATA_DIR, "ablation_results.json")) as f:
        ab = json.load(f)

    # 1. Bonn-Gatchina 2103.09680 Table 3 (1.2-2.2 GeV: 7 scalar states)
    bg_t3 = [
        ("f0(1370)", 1370.0, 38.0, 13.0,  69.0),
        ("f0(1500)", 1483.0,  9.0,  3.0,  47.0),
        ("f0(1710)", 1700.0,  6.0, 23.0,  56.0),
        ("f0(1770)", 1765.0, 24.0, 60.0, 181.0),
        ("f0(2020)", 1925.0, 42.0, 55.0, 145.0),
        ("f0(2100)", 2075.0, 20.0, 32.0, 108.0),
        ("f0(2200)", 2200.0,  5.0,  5.0,  49.0),
    ]
    bg_labels = [x[0] for x in bg_t3]
    bg_2body = [x[2] + x[3] for x in bg_t3]
    bg_tot = [x[4] for x in bg_t3]
    # Exact J/psi-rest-frame photon momentum k_gamma = (M_Jpsi^2 - M^2) / (2 M_Jpsi) for E1 Gamma propto k_gamma^3
    bg_kg = [(M_JPSI ** 2 - (x[1] / 1000.0) ** 2) / (2.0 * M_JPSI) for x in bg_t3]
    bg_2body_e1 = [w / (kg ** 3) for w, kg in zip(bg_2body, bg_kg)]
    bg_summary = {
        "two_body_raw": _conc(bg_2body, bg_labels),
        "all_decays_raw": _conc(bg_tot, bg_labels),
        "two_body_E1": _conc(bg_2body_e1, bg_labels),
    }

    # 2. Published JPAC 2110.00027 models (1.2-2.25 GeV, Gamma < 520 MeV)
    jpac_conc = {}
    for tag in ("inputstartcm3c3", "inputstartcm5newc3", "inputstartcmnew2c3"):
        ps = [p for p in gb["models"][tag]["S_poles"] if 1200.0 <= p["M_MeV"] <= 2250.0 and p["Gamma_MeV"] < 520.0]
        lbs = [f"{p['M_MeV']:.1f}" for p in ps]
        w_raw = [p["BR_2body_1e5"] for p in ps]
        kgs = [(M_JPSI ** 2 - (p["M_MeV"] / 1000.0) ** 2) / (2.0 * M_JPSI) for p in ps]
        w_e1 = [w / (kg ** 3) for w, kg in zip(w_raw, kgs)]
        jpac_conc[tag] = {
            "poles": [{"M_MeV": p["M_MeV"], "Gamma_MeV": p["Gamma_MeV"], "BR_2body_1e5": p["BR_2body_1e5"]} for p in ps],
            "two_body_raw": _conc(w_raw, lbs),
            "two_body_E1": _conc(w_e1, lbs),
        }

    # 3. Axis 1 Barrelet reversal exact deltas
    axis1_deltas = {
        "Sonly_NP3_rb_minus_bb": float(ab["A1_rb_Sonly_NP3"]["chi2"] - ab["A1_bb_Sonly_NP3"]["chi2"]),
        "Sonly_NP5_rb_minus_bb": float(ab["A1_rb_Sonly_NP5"]["chi2"] - ab["A1_bb_Sonly_NP5"]["chi2"]),
        "Full_NP3_rb_minus_bb":  float(ab["A1_rb_full_NP3"]["chi2"] - ab["A1_bb_full_NP3"]["chi2"]),
        "Full_NP5_rb_minus_NP3_bb": float(ab["A1_rb_full_NP5"]["chi2"] - ab["A1_bb_full_NP3"]["chi2"]),
        "Full_NP5_rb_BIC_minus_NP3_bb": float(ab["A1_rb_full_NP5"]["BIC"] - ab["A1_bb_full_NP3"]["BIC"]),
        "total_swing_NP3": float((ab["A1_rb_full_NP3"]["chi2"] - ab["A1_bb_full_NP3"]["chi2"]) -
                                 (ab["A1_rb_Sonly_NP3"]["chi2"] - ab["A1_bb_Sonly_NP3"]["chi2"])),
    }

    # 4. Strict nested-hierarchy monotonicity verification
    chains = {
        "A2_Kmatrix_NP3_to_NP6": ["A1_bb_full_NP3", "A2_NP4", "A2_NP5", "A2_NP6"],
        "A2_CDD_NP3_to_NP4": ["A2_CDD_NP3", "A2_CDD_NP4"],
        "A2_BG_hybrid_3BW_to_4BW": ["A2_BG_hybrid_3BW", "A2_BG_hybrid_4BW"],
        "A3_channels_2_3_4": ["A3_2ch", "A1_bb_full_NP3", "A3_4ch"],
        "A3_bg_0_1_2": ["A3_bg0", "A1_bb_full_NP3", "A3_bg2"],
        "A4_4pi_NP4_to_NP6": ["A4_4pi_NP4_scat", "A4_4pi_NP5_scat", "A4_4pi_NP6_scat"],
    }
    monotonicity = {}
    for cname, mlist in chains.items():
        chi2s = [round(ab[m]["chi2"], 2) for m in mlist]
        is_mono = all(chi2s[i + 1] <= chi2s[i] + 1e-6 for i in range(len(chi2s) - 1))
        monotonicity[cname] = {"models": mlist, "chi2": chi2s, "strictly_monotonic": is_mono}

    # 5. Bounded-marker error-bar sensitivity & 32 vs 64 start convergence
    def extract_main_poles(mname):
        ps = [p for p in ab[mname]["poles_S"] if p["Gamma_MeV"] < 520.0]
        return [{"M_MeV": round(p["M_MeV"], 1), "Gamma_MeV": round(p["Gamma_MeV"], 1),
                 "R_K_over_pi_phys": round(p["R_K_over_pi_phys"], 2),
                 "BR_2body_1e5": round(p["BR_2body_1e5"], 1)} for p in ps]

    sens_and_conv = {
        "A1_bb_full_NP3_32starts": {"chi2": round(ab["A1_bb_full_NP3"]["chi2"], 2), "poles": extract_main_poles("A1_bb_full_NP3")},
        "Conv_NP3_64starts":       {"chi2": round(ab["Conv_NP3_64starts"]["chi2"], 2), "poles": extract_main_poles("Conv_NP3_64starts")},
        "S_bounded_0p5":           {"chi2": round(ab["S_bounded_0p5"]["chi2"], 2), "poles": extract_main_poles("S_bounded_0p5")},
        "S_bounded_1p5":           {"chi2": round(ab["S_bounded_1p5"]["chi2"], 2), "poles": extract_main_poles("S_bounded_1p5")},
    }

    # 6. Wide-box 1st-sheet causality audit + CDD real-axis sub-threshold zero check
    flagship = ["A1_bb_full_NP3", "A2_NP5", "A2_CDD_NP3", "A3_4ch", "A4_4pi_CDD_NP4_scat"]
    wide_box_audit = {}
    for mname in flagship:
        rec = ab[mname]
        mod = _make_model(rec["spec"])
        p = mod.unpack(np.array(rec["theta"], dtype=np.float64))
        is_cdd = (mod.model_type == "cdd")
        w_std = count_first_sheet_poles(
            mod.masses, mod.Js_S, mod.sL, p["gS"], p["m2S"],
            p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
            re_range=(1.0, 2.5), im_range=(0.01, 0.50), n_edge=120,
            is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"]
        )
        w_wide = count_first_sheet_poles(
            mod.masses, mod.Js_S, mod.sL, p["gS"], p["m2S"],
            p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
            re_range=(0.3, 3.2), im_range=(0.005, 1.50), n_edge=200,
            is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"]
        )
        wide_box_audit[mname] = {
            "S_winding_std_box": float(w_std),
            "S_winding_wide_box": float(w_wide),
        }

    # Check real-axis s < 4*m_pi^2 zeros on all 3 CDD models (bound states [0, 4m_pi^2) vs spacelike s < 0)
    cdd_real_zeros = {}
    s_th_pi = 4.0 * M_PI0 ** 2
    s_scan = np.concatenate([np.linspace(-2.0, -1e-4, 2000), np.linspace(1e-5, s_th_pi - 1e-5, 200)])
    for mname in ["A2_CDD_NP3", "A2_CDD_NP4", "A4_4pi_CDD_NP4_scat"]:
        rec = ab[mname]
        mod = _make_model(rec["spec"])
        p = mod.unpack(np.array(rec["theta"], dtype=np.float64))
        sheets = tuple([1] * mod.nch)
        def det_real(s_val):
            return float(np.real(np.linalg.det(eval_D_complex_cdd(
                complex(s_val, 0.0), mod.masses, mod.Js_S, mod.sL, sheets,
                p["gS"], p["m2S"], p["L0S"], p["L1S"]
            ))))
        vals = [det_real(sv) for sv in s_scan]
        zeros_phys, zeros_spacelike = [], []
        for i in range(len(s_scan) - 1):
            if vals[i] * vals[i + 1] < 0 and abs(vals[i]) < 1e6 and abs(vals[i + 1]) < 1e6:
                try:
                    sr = brentq(det_real, s_scan[i], s_scan[i + 1], xtol=1e-10)
                    if abs(det_real(sr)) < 1e-5:
                        if sr >= 0.0:
                            zeros_phys.append(round(float(sr), 6))
                        else:
                            zeros_spacelike.append(round(float(sr), 6))
                except Exception:
                    pass
        cdd_real_zeros[mname] = {
            "physical_bound_states_in_0_to_4mpi2": zeros_phys,
            "spacelike_zeros_in_m2_to_0": zeros_spacelike,
        }

    # 7. Single-bin noise-spike diagnostic for A2_NP5/NP6 vs A1_bb_full_NP3
    def top_bin_delta(base_name, high_name):
        mb = _make_model(ab[base_name]["spec"])
        mh = _make_model(ab[high_name]["spec"])
        rb = mb.residuals(np.array(ab[base_name]["theta"], dtype=np.float64)) ** 2
        rh = mh.residuals(np.array(ab[high_name]["theta"], dtype=np.float64)) ** 2
        # Sum chi2 per mass bin across all 6 BESIII observables (101 bins)
        n = mb.n_bins
        cb = sum(rb[k * n:(k + 1) * n] for k in range(6))
        ch = sum(rh[k * n:(k + 1) * n] for k in range(6))
        diff = cb - ch
        idx_max = int(np.argmax(diff))
        return {
            "total_dchi2_besiii": round(float(np.sum(diff)), 2),
            "top_bin_index": idx_max,
            "top_bin_mass_GeV": round(float(mb.m_arr[idx_max]), 4),
            "top_bin_dchi2": round(float(diff[idx_max]), 2),
        }

    spike_audit = {
        "A2_NP5_vs_A1_bb_full_NP3": top_bin_delta("A1_bb_full_NP3", "A2_NP5"),
        "A2_NP6_vs_A2_NP5": top_bin_delta("A2_NP5", "A2_NP6"),
        "S_bounded_1p5_all_poles_including_broad": [
            {"M_MeV": round(p["M_MeV"], 1), "Gamma_MeV": round(p["Gamma_MeV"], 1),
             "BR_2body_1e5": round(p["BR_2body_1e5"], 1)}
            for p in ab["S_bounded_1p5"]["poles_S"]
        ],
    }

    out = {
        "bonn_gatchina_table3_concentration": bg_summary,
        "jpac_published_concentration": jpac_conc,
        "axis1_barrelet_reversal": axis1_deltas,
        "nested_monotonicity_audit": monotonicity,
        "sensitivity_and_multistart_poles": sens_and_conv,
        "wide_box_causality_audit": wide_box_audit,
        "cdd_subthreshold_real_zeros": cdd_real_zeros,
        "single_bin_spike_and_broad_pole_audit": spike_audit,
    }
    out_path = os.path.join(DATA_DIR, "summary_benchmarks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))
    assert all(v["strictly_monotonic"] for v in monotonicity.values()), "Nested monotonicity check failed!"
    print(f"\nALL 6 nested hierarchies strictly monotonic! Saved {out_path}")


if __name__ == "__main__":
    main()
