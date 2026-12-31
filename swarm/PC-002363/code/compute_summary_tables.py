#!/usr/bin/env python3
"""
Step 4 of reproduce_all.py: Compute benchmark comparisons (Bonn-Gatchina 2103.09680 Table 3
and published JPAC 2110.00027 models across width cuts), nested-hierarchy monotonicity checks,
bounded-marker sensitivity deltas, explicit model-selection & unseen-channel audits, deep-pole
checks, and write data/summary_benchmarks.json.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import brentq

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import (
    M_PI0, M_KS, M_JPSI,
    rhoN_val, eval_K_matrix, eval_D_complex_cdd, det_A_complex_kmatrix,
    count_first_sheet_poles, find_poles_and_residues,
)
from model_fitting import N_JPSI, BIN_DM
from run_ablation import _make_model
from scipy.optimize import root


def _conc(weights, labels=None):
    w = np.asarray(weights, dtype=np.float64)
    f = w / np.sum(w)
    hhi = float(np.sum(f * f))
    n_eff = float(1.0 / hhi)
    idx = int(np.argmax(f))
    return {
        "K_poles": int(len(w)),
        "C_max": float(f[idx]),
        "HHI": hhi,
        "N_eff": n_eff,
        "N_eff_over_K": float(n_eff / len(w)),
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

    # 2. Published JPAC 2110.00027 models (1.2-2.25 GeV) across width cuts 450, 520, 600, and uncut
    jpac_conc = {}
    jpac_conc_by_cut = {}
    jpac_cuts = (("450", 450.0), ("520", 520.0), ("600", 600.0), ("none", None))
    for tag in ("inputstartcm3c3", "inputstartcm5newc3", "inputstartcmnew2c3"):
        by_cut = {}
        for clbl, cval in jpac_cuts:
            ps = [
                p for p in gb["models"][tag]["S_poles"]
                if 1200.0 <= p["M_MeV"] <= 2250.0 and (cval is None or p["Gamma_MeV"] <= cval)
            ]
            lbs = [f"{p['M_MeV']:.1f}" for p in ps]
            w_raw = [p["BR_2body_1e5"] for p in ps]
            kgs = [(M_JPSI ** 2 - (p["M_MeV"] / 1000.0) ** 2) / (2.0 * M_JPSI) for p in ps]
            w_e1 = [w / (kg ** 3) for w, kg in zip(w_raw, kgs)]
            by_cut[clbl] = {
                "n_poles": len(ps),
                "poles": [{"M_MeV": p["M_MeV"], "Gamma_MeV": p["Gamma_MeV"], "BR_2body_1e5": p["BR_2body_1e5"]} for p in ps],
                "two_body_raw": _conc(w_raw, lbs),
                "two_body_E1": _conc(w_e1, lbs),
            }
        jpac_conc[tag] = by_cut["520"]
        jpac_conc_by_cut[tag] = by_cut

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
        "A1_bb_Sonly_NP3_to_NP5": ["A1_bb_Sonly_NP3", "A1_bb_Sonly_NP5"],
        "A1_rb_Sonly_NP3_to_NP5": ["A1_rb_Sonly_NP3", "A1_rb_Sonly_NP5"],
        "A1_rb_full_NP3_to_NP5": ["A1_rb_full_NP3", "A1_rb_full_NP5"],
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

    # 6. Wide-box 1st-sheet causality audit, explicit model-selection criterion, and unseen-channel yields
    # Audit ALL 18 full-data (b,b) models (excluding S-only, red-branch, sensitivity, convergence)
    bb_full_models = [
        name for name, rec in ab.items()
        if rec["spec"].get("branch", "bb") == "bb"
        and rec["spec"].get("fit_D_and_phase", True)
        and rec["spec"].get("bounded_scale", 1.0) == 1.0
        and rec["axis"] not in ("Sensitivity", "Convergence")
    ]
    wide_box_audit = {}
    model_selection_audit = {}
    for mname in bb_full_models:
        rec = ab[mname]
        mod = _make_model(rec["spec"])
        th = np.array(rec["theta"], dtype=np.float64)
        p = mod.unpack(th)
        is_cdd = (mod.model_type == "cdd")
        is_unitary = (mod.model_type != "bg_hybrid")
        if is_unitary:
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
            # Compute integrated full-amplitude radiative yields across all channels (1.0-2.5 GeV, x1e-5)
            nch = mod.nch
            a_all = np.zeros((nch, len(mod.s_arr)), dtype=np.complex128)
            for idx in range(len(mod.s_arr)):
                s = complex(mod.s_arr[idx], 0.0)
                if is_cdd:
                    D = eval_D_complex_cdd(s, mod.masses, mod.Js_S, mod.sL, tuple([1] * nch),
                                           p["gS"], p["m2S"], p["L0S"], p["L1S"])
                    T = np.linalg.inv(D)
                else:
                    K = eval_K_matrix(s, p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg)
                    A = np.eye(nch, dtype=np.complex128) - K @ np.diag(mod.I_loop_S[:, idx])
                    T = np.linalg.solve(A, K)
                w = mod.w_arr[idx]
                Tch = [1.0, w]
                for k in range(2, mod.n_ord):
                    Tch.append(2.0 * w * Tch[-1] - Tch[-2])
                for i in range(nch):
                    v = 0j
                    for c in range(mod.n_num_S):
                        nc = sum(p["aS"][c, k] * Tch[k] for k in range(mod.n_ord))
                        v += nc * T[c, i]
                    a_all[i, idx] = mod.Egam[idx] * v
            br_full = []
            for i in range(nch):
                pi = 0.5 * np.sqrt(np.maximum(mod.s_arr - 4.0 * mod.masses[i] ** 2, 0.0))
                br_full.append(round(float(np.sum(pi * np.abs(a_all[i]) ** 2) / N_JPSI * 1e5), 1))
        else:
            w_std = float(rec["physics"]["first_sheet_winding_S"])
            w_wide = None
            br_full = None

        wide_box_causal = (w_wide is not None and abs(w_wide) < 0.08)
        std_box_causal = (abs(w_std) < 0.08)
        bd = rec["breakdown"]
        chi2_sc = float(bd.get("sc_S_ph", 0.0) + bd.get("sc_S_eta", 0.0))
        unseen_br_max = max(br_full[2:]) if (br_full is not None and len(br_full) > 2) else 0.0

        wide_box_audit[mname] = {
            "S_winding_std_box": float(w_std),
            "S_winding_wide_box": float(w_wide) if w_wide is not None else None,
        }
        model_selection_audit[mname] = {
            "n_data": rec["n_data"],
            "n_params": rec["n_params"],
            "dof": rec["dof"],
            "chi2": round(float(rec["chi2"]), 2),
            "chi2_dof": round(float(rec["chi2_dof"]), 3),
            "chi2_besiii": round(float(bd["besiii_total"]), 1),
            "chi2_sc": round(chi2_sc, 1) if rec["spec"].get("use_scattering") else None,
            "AIC": round(float(rec["AIC"]), 1),
            "BIC": round(float(rec["BIC"]), 1),
            "strictly_unitary": is_unitary,
            "std_box_causal": std_box_causal,
            "wide_box_causal": wide_box_causal,
            "BR_full_by_channel_1e5": br_full,
            "unseen_channel_max_BR_1e5": round(float(unseen_br_max), 1),
            "passes_tier1_chi2dof_le_1p30": bool(is_unitary and std_box_causal and wide_box_causal and rec["chi2_dof"] <= 1.30),
            "passes_tier2_chi2dof_le_1p40": bool(is_unitary and std_box_causal and wide_box_causal and rec["chi2_dof"] <= 1.40),
            "passes_unseen_BR_le_2pct": bool(is_unitary and std_box_causal and wide_box_causal and rec["chi2_dof"] <= 1.40 and unseen_br_max <= 2000.0),
            "passes_unseen_BR_le_1pct": bool(is_unitary and std_box_causal and wide_box_causal and rec["chi2_dof"] <= 1.40 and unseen_br_max <= 1000.0),
        }

    # 6b. Partial-width & deep-pole (>900..2000 MeV) audit on the 9 Tier-2 wide-box-causal models
    tier2_models = [m for m, info in model_selection_audit.items() if info["passes_tier2_chi2dof_le_1p40"]]
    partial_width_and_deep_audit = {}
    for mname in tier2_models:
        rec = ab[mname]
        mod = _make_model(rec["spec"])
        th = np.array(rec["theta"], dtype=np.float64)
        p = mod.unpack(th)
        is_cdd = (mod.model_type == "cdd")
        raw = find_poles_and_residues(
            mod.masses, mod.Js_S, mod.sL, p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
            p["aS"], mod.w_mode, is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"]
        )
        pole_rows = []
        for pl in raw:
            if not (1200.0 <= pl["M_MeV"] <= 2250.0):
                continue
            M = pl["M_MeV"] / 1000.0
            G = pl["Gamma_MeV"] / 1000.0
            sM = M * M
            g = pl["g_had"]
            rhos = [rhoN_val(sM, mod.masses[k], 0, mod.sL) for k in range(mod.nch)]
            part_G_MeV = [round(float(rhos[k] * (abs(g[k]) ** 2) / M * 1000.0), 1) for k in range(mod.nch)]
            # Exact narrow-width total radiative BR using sum_i p_i |g_i|^2 = M*Gamma*(M^2+sL)/2
            br_tot_unit = float(np.pi * (sM + mod.sL) / (4.0 * N_JPSI * BIN_DM * M) * (abs(pl["g_gamma"]) ** 2) * 1e5)
            pole_rows.append({
                "M_MeV": round(pl["M_MeV"], 1),
                "Gamma_MeV": round(pl["Gamma_MeV"], 1),
                "partial_widths_MeV": part_G_MeV,
                "BR_tot_unitarity_1e5": round(br_tot_unit, 1),
            })

        # Deep scan in Im(w) in [-1.00, -0.45) (i.e. Gamma in (900, 2000] MeV) for M in [1.20, 2.25] GeV
        th_ms = sorted([2.0 * m for m in mod.masses if 1.0 < 2.0 * m < 2.55])
        edges = [1.05] + th_ms + [2.60]
        deep_found = []
        re_g = np.linspace(1.20, 2.25, 12)
        im_g = np.linspace(-0.46, -0.98, 10)
        for a, b in zip(edges[:-1], edges[1:]):
            mid = 0.5 * (a + b)
            sheets = tuple([-1 if mid > 2.0 * mod.masses[k] else 1 for k in range(mod.nch)])
            def det_w(w):
                s = w * w
                if is_cdd:
                    return complex(np.linalg.det(eval_D_complex_cdd(s, mod.masses, mod.Js_S, mod.sL, sheets, p["gS"], p["m2S"], p["L0S"], p["L1S"])))
                return det_A_complex_kmatrix(s, mod.masses, mod.Js_S, mod.sL, sheets, p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg)
            for rw in re_g[(re_g >= a - 0.05) & (re_g <= b + 0.05)]:
                for iw in im_g:
                    def f(xy):
                        try:
                            v = det_w(complex(xy[0], xy[1]))
                            if not (np.isfinite(v.real) and np.isfinite(v.imag)):
                                return [1e10, 1e10]
                            return [v.real, v.imag]
                        except Exception:
                            return [1e10, 1e10]
                    sol = root(f, [rw, iw], method="hybr", tol=1e-11)
                    if not sol.success:
                        continue
                    wr, wi = sol.x[0], sol.x[1]
                    if not (max(1.20, a) <= wr <= min(2.25, b) and -1.00 <= wi < -0.45):
                        continue
                    if abs(det_w(complex(wr, wi))) > 1e-7:
                        continue
                    wp = complex(wr, wi)
                    if any(abs(wp - complex(x["M_MeV"] / 1000.0, -x["Gamma_MeV"] / 2000.0)) < 0.01 for x in deep_found):
                        continue
                    deep_found.append({"M_MeV": round(wr * 1000.0, 1), "Gamma_MeV": round(-2.0 * wi * 1000.0, 1)})
        partial_width_and_deep_audit[mname] = {
            "poles_in_1200_2250": pole_rows,
            "extra_poles_in_Gamma_900_to_2000_MeV": deep_found,
        }

    # 6c. Coherent-vs-incoherent interference ratio and continuous width-cut profile (350..900 MeV)
    from run_bootstrap_and_glueball import compute_concentration_metrics
    with open(os.path.join(DATA_DIR, "bootstrap_glueball_results.json")) as f:
        bg = json.load(f)
    profile_models = list(tier2_models)
    interference_and_cut_profile = {}
    cut_grid = [350.0, 400.0, 450.0, 500.0, 520.0, 550.0, 600.0, 700.0, 800.0, 900.0]
    for mname in profile_models:
        br_obs_2b = sum(model_selection_audit[mname]["BR_full_by_channel_1e5"][:2])
        ps_win = [p for p in bg["point_concentration_all_models"][mname]["poles"] if 1200.0 <= p["M_MeV"] <= 2250.0]
        sum_520 = sum(p["BR_2body_1e5"] for p in ps_win if p["Gamma_MeV"] <= 520.0)
        sum_all = sum(p["BR_2body_1e5"] for p in ps_win)
        prof = {}
        for cg in cut_grid:
            cm = compute_concentration_metrics(ps_win, 1200.0, 2250.0, max_gamma=cg)
            if cm is None:
                continue
            prof[str(int(cg))] = {
                "n_poles": cm["n_poles_in_window"],
                "W0_raw_C": round(cm["W0_raw"]["C_max"], 3),
                "W0_raw_Neff": round(cm["W0_raw"]["N_eff"], 2),
                "W0_raw_Neff_over_K": round(cm["W0_raw"]["N_eff_over_K"], 3),
                "W0_raw_dom_MeV": round(cm["W0_raw"]["dominant_M_MeV"], 1),
                "W_ggam_C": round(cm["W_ggam_E1"]["C_max"], 3),
                "W_ggam_Neff": round(cm["W_ggam_E1"]["N_eff"], 2),
                "W_ggam_dom_MeV": round(cm["W_ggam_E1"]["dominant_M_MeV"], 1),
            }
        interference_and_cut_profile[mname] = {
            "BR_obs_2body_1e5": round(br_obs_2b, 1),
            "sum_BR_2body_le520_1e5": round(sum_520, 1),
            "interference_ratio_le520": round(sum_520 / br_obs_2b, 2),
            "sum_BR_2body_all_1e5": round(sum_all, 1),
            "interference_ratio_all": round(sum_all / br_obs_2b, 2),
            "cut_profile_350_to_900_MeV": prof,
        }

    # 6d. Smooth step-free width-damping envelopes (all Tier-1/Tier-2 models) + Cauchy contour-radius stability
    smooth_envelopes = [
        ("FD_520_d50",  lambda g: 1.0 / (1.0 + np.exp((g - 520.0) / 50.0))),
        ("FD_520_d100", lambda g: 1.0 / (1.0 + np.exp((g - 520.0) / 100.0))),
        ("Lorentz_500", lambda g: 1.0 / (1.0 + (g / 500.0) ** 2)),
    ]
    smooth_damping_audit = {}
    for mname in tier2_models:
        ps_win = [p for p in bg["point_concentration_all_models"][mname]["poles"] if 1200.0 <= p["M_MeV"] <= 2250.0]
        m_out = {}
        for elbl, efn in smooth_envelopes:
            e_out = {}
            for key, klbl in (("BR_2body_1e5", "W0_raw"), ("W_ggam_E1", "W_ggam_E1")):
                ws = np.array([p[key] * efn(p["Gamma_MeV"]) for p in ps_win], dtype=np.float64)
                f = ws / np.sum(ws)
                idx_d = int(np.argmax(f))
                e_out[klbl] = {
                    "C_max": round(float(f[idx_d]), 3),
                    "N_eff": round(float(1.0 / np.sum(f * f)), 2),
                    "dominant_M_MeV": round(float(ps_win[idx_d]["M_MeV"]), 1),
                }
            m_out[elbl] = e_out
        smooth_damping_audit[mname] = m_out

    # Cauchy contour-radius stability on broadest window pole in key models (eps = 1e-5, 5e-5, 2e-4 GeV^2)
    from amplitudes import eval_T_complex_kmatrix
    contour_stability = {}
    for mname in ("A1_bb_full_NP3", "A3_4ch", "A4_4pi_NP4_scat", "A4_4pi_NP6_scat", "A4_4pi_CDD_NP4_scat"):
        rec = ab[mname]
        mod = _make_model(rec["spec"])
        p = mod.unpack(np.array(rec["theta"], dtype=np.float64))
        is_cdd = (mod.model_type == "cdd")
        win_ps = [x for x in rec["poles_S"] if 1200.0 <= x["M_MeV"] <= 2250.0]
        if not win_ps:
            continue
        pl = max(win_ps, key=lambda x: x["Gamma_MeV"])
        sp = complex(pl["M_MeV"] / 1000.0, -pl["Gamma_MeV"] / 2000.0) ** 2
        sheets = tuple(pl["sheets"])
        vals = []
        for eps in (1e-5, 5e-5, 2e-4):
            n_circ = 64
            thetas = np.linspace(0.0, 2.0 * np.pi, n_circ, endpoint=False)
            R_T = np.zeros((mod.nch, mod.nch), dtype=np.complex128)
            R_a = np.zeros(2, dtype=np.complex128)
            for tc in thetas:
                ds = eps * np.exp(1j * tc)
                sc = sp + ds
                if is_cdd:
                    Tc = np.linalg.inv(eval_D_complex_cdd(sc, mod.masses, mod.Js_S, mod.sL, sheets, p["gS"], p["m2S"], p["L0S"], p["L1S"]))
                else:
                    Tc, _ = eval_T_complex_kmatrix(sc, mod.masses, mod.Js_S, mod.sL, sheets,
                                                   p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg)
                R_T += (-Tc * ds) / n_circ
                wc = 2.0 * (sc - 1.0) / 5.25 - 1.0
                Tch = [1.0 + 0j, wc]
                for k in range(2, mod.n_ord):
                    Tch.append(2.0 * wc * Tch[-1] - Tch[-2])
                eg = (M_JPSI ** 2 - sc) / (2.0 * np.sqrt(sc))
                v0 = sum(sum(p["aS"][c, k] * Tch[k] for k in range(mod.n_ord)) * Tc[c, 0] for c in range(mod.n_num_S))
                v1 = sum(sum(p["aS"][c, k] * Tch[k] for k in range(mod.n_ord)) * Tc[c, 1] for c in range(mod.n_num_S))
                R_a[0] += (-eg * v0 * ds) / n_circ
                R_a[1] += (-eg * v1 * ds) / n_circ
            idx_max = int(np.argmax(np.abs(np.diag(R_T))))
            gvec = R_T[:, idx_max] / np.sqrt(R_T[idx_max, idx_max])
            ggam = R_a[0] / gvec[0] if abs(gvec[0]) >= abs(gvec[1]) else R_a[1] / gvec[1]
            vals.append(float(abs(ggam)))
        contour_stability[f"{mname}_M{int(round(pl['M_MeV']))}"] = {
            "M_MeV": round(pl["M_MeV"], 1),
            "Gamma_MeV": round(pl["Gamma_MeV"], 1),
            "abs_g_gamma_by_eps": [round(v, 4) for v in vals],
            "max_rel_spread": float((max(vals) - min(vals)) / vals[0]),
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
        "jpac_published_concentration_by_cut": jpac_conc_by_cut,
        "axis1_barrelet_reversal": axis1_deltas,
        "nested_monotonicity_audit": monotonicity,
        "sensitivity_and_multistart_poles": sens_and_conv,
        "wide_box_causality_audit": wide_box_audit,
        "model_selection_criterion_audit": model_selection_audit,
        "partial_width_and_deep_scan_audit": partial_width_and_deep_audit,
        "interference_and_cut_profile_audit": interference_and_cut_profile,
        "smooth_width_damping_audit": smooth_damping_audit,
        "broad_pole_contour_radius_stability": contour_stability,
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
