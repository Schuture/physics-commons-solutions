"""
Standalone Mixing-Model Sensitivity, ODE Calibration Audit, and Matched-f_s Summary Suite
for PC-013338.

Reads the derived outputs in data/ (ensemble_summary.json, attribution_summary.json,
full_mission_lmax_convergence.json, oxygen_ode_120tubes.csv) and uses oxygen_freezein.py
directly (no raw data downloads required; runs in < 1 s).

Produces data/mixing_sensitivity.json containing:
  1. Exact verification & full Strong/Weak tables (including full T_loop and (Fe/O)_closed
     ranges for BOTH Case A [deep-CH open endmember] and Case B [ODE-H2 open endmember])
     across nominal, polarity-verified, hypothetical matrix-inverted means (legacy key
     'deconvolved_means'), slow-wind-only, and strict-consensus subsets.
  2. Sensitivity of alpha_IR^(Fe) to the assumed open-flux abundance (Fe/O)_open, quantifying
     both the incremental excess above matched-f_s / slow-wind weak-field baselines and the
     critical open-flux FIP enhancement factor F_open,crit at which alpha_IR^(Fe) = 0.
  3. Exact audit of the 120-tube 1D oxygen freeze-in ODE deep-coronal-hole calibration
     shortfall (H2 and H3 vs observed deep-CH O7+/O6+).
  4. Complete matched-f_s table across all 12 tested configurations (including KPVT R_ss=3.5
     and MDI R_ss=2.5) with KPVT R_ss monotonicity diagnostics.
  5. Diagnostic audit of the hypothetical 4x4 nominal-to-perturbed matrix inversion across
     all 15 MC-enabled ensemble members (including non-monotonic Mid > Strong artifacts).
"""

import os
import sys
import json
import math
import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
sys.path.insert(0, HERE)

from oxygen_freezein import (
    oxygen_cie_fractions,
    invert_freezein_temperature,
    solve_interchange_mixing_alpha,
)


def main():
    with open(os.path.join(DATA_DIR, "ensemble_summary.json")) as f:
        ens = json.load(f)
    with open(os.path.join(DATA_DIR, "attribution_summary.json")) as f:
        attr = json.load(f)
    with open(os.path.join(DATA_DIR, "full_mission_lmax_convergence.json")) as f:
        lmax_conv = json.load(f)
    ode_df = pd.read_csv(os.path.join(DATA_DIR, "oxygen_ode_120tubes.csv"))

    # 1. Complete Case A and Case B mixing tables (Strong & Weak, nominal & full ranges)
    ode_grp = attr["oxygen_1d_ode_real_tubes"]["by_group"]
    ch_fracs = oxygen_cie_fractions(1.12e6)
    open_A = {"y6": ch_fracs[6], "y7": ch_fracs[7], "FeO": 0.0594}
    open_Bs = {
        "y6": ode_grp["near_strong"]["y6_H2_med"],
        "y7": ode_grp["near_strong"]["y7_H2_med"],
        "FeO": 0.0594,
    }
    open_Bw = {
        "y6": ode_grp["near_weak"]["y6_H2_med"],
        "y7": ode_grp["near_weak"]["y7_H2_med"],
        "FeO": 0.0594,
    }

    strict = attr["cross_ensemble_consensus"]["kpvt_strict_rss_mc_pol_consensus"]
    scenarios = dict(attr["interchange_reconnection_bounds"]["scenarios"])
    scenarios["strict_consensus_medians"] = {
        "strong": [strict["O7_O6"]["med_a"], strict["Fe_O"]["med_a"]],
        "weak": [strict["O7_O6"]["med_b"], strict["Fe_O"]["med_b"]],
    }
    scenarios["strict_consensus_slow_only"] = {
        "strong": [strict["slow_only_O7_O6"]["med_a"], strict["slow_only_Fe_O"]["med_a"]],
        "weak": [strict["slow_only_O7_O6"]["med_b"], strict["slow_only_Fe_O"]["med_b"]],
    }

    T_grid = [1.8, 2.0, 2.2, 2.5, 3.0]
    Fe_cl_grid = [0.15, 0.17, 0.20, 0.24]

    mixing_tables = {}
    max_verify_diff = 0.0
    for sname, vals in scenarios.items():
        s_o7, s_fe = vals["strong"]
        w_o7, w_fe = vals["weak"]

        grid_A, grid_B = [], []
        for T_mk in T_grid:
            cf = oxygen_cie_fractions(T_mk * 1e6)
            for fe_cl in Fe_cl_grid:
                ao_sA, afe_sA = solve_interchange_mixing_alpha(
                    s_o7, s_fe, open_A["y6"], open_A["y7"], open_A["FeO"], cf[6], cf[7], fe_cl
                )
                ao_wA, afe_wA = solve_interchange_mixing_alpha(
                    w_o7, w_fe, open_A["y6"], open_A["y7"], open_A["FeO"], cf[6], cf[7], fe_cl
                )
                ao_sB, afe_sB = solve_interchange_mixing_alpha(
                    s_o7, s_fe, open_Bs["y6"], open_Bs["y7"], open_Bs["FeO"], cf[6], cf[7], fe_cl
                )
                ao_wB, afe_wB = solve_interchange_mixing_alpha(
                    w_o7, w_fe, open_Bw["y6"], open_Bw["y7"], open_Bw["FeO"], cf[6], cf[7], fe_cl
                )
                grid_A.append({
                    "T_loop_MK": T_mk, "FeO_closed": fe_cl,
                    "alpha_O_strong": round(ao_sA, 4), "alpha_Fe_strong": round(afe_sA, 4),
                    "alpha_O_weak": round(ao_wA, 4), "alpha_Fe_weak": round(afe_wA, 4),
                    "alpha_Fe_diff": round(afe_sA - afe_wA, 4),
                })
                grid_B.append({
                    "T_loop_MK": T_mk, "FeO_closed": fe_cl,
                    "alpha_O_strong": round(ao_sB, 4), "alpha_Fe_strong": round(afe_sB, 4),
                    "alpha_O_weak": round(ao_wB, 4), "alpha_Fe_weak": round(afe_wB, 4),
                    "alpha_O_diff": round(ao_sB - ao_wB, 4),
                })

        nom_A = [g for g in grid_A if g["T_loop_MK"] == 2.2 and g["FeO_closed"] == 0.17][0]
        nom_B = [g for g in grid_B if g["T_loop_MK"] == 2.2 and g["FeO_closed"] == 0.17][0]

        # Cross-check against attribution_summary.json for the 4 core scenarios
        if sname in attr["interchange_reconnection_bounds"]["inversions"]:
            ref_inv = attr["interchange_reconnection_bounds"]["inversions"][sname]
            for key in ["alpha_O_strong", "alpha_Fe_strong", "alpha_O_weak", "alpha_Fe_weak"]:
                max_verify_diff = max(
                    max_verify_diff,
                    abs(nom_A[key] - ref_inv["CaseA_deepCH_open_base"]["nominal_T2p2_Fe0p17"][key]),
                    abs(nom_B[key] - ref_inv["CaseB_ODE_expanded_open_base"]["nominal_T2p2_Fe0p17"][key]),
                )

        mixing_tables[sname] = {
            "strong_O76_FeO": [round(s_o7, 5), round(s_fe, 5)],
            "weak_O76_FeO": [round(w_o7, 5), round(w_fe, 5)],
            "T_freeze_strong_MK": round(invert_freezein_temperature(s_o7) / 1e6, 3),
            "T_freeze_weak_MK": round(invert_freezein_temperature(w_o7) / 1e6, 3),
            "CaseA_deepCH_open": {
                "nominal_T2p2_Fe0p17": nom_A,
                "alpha_Fe_strong_range": [min(g["alpha_Fe_strong"] for g in grid_A), max(g["alpha_Fe_strong"] for g in grid_A)],
                "alpha_Fe_weak_range": [min(g["alpha_Fe_weak"] for g in grid_A), max(g["alpha_Fe_weak"] for g in grid_A)],
                "alpha_O_strong_range": [min(g["alpha_O_strong"] for g in grid_A), max(g["alpha_O_strong"] for g in grid_A)],
                "alpha_O_weak_range": [min(g["alpha_O_weak"] for g in grid_A), max(g["alpha_O_weak"] for g in grid_A)],
            },
            "CaseB_ODE_H2_open": {
                "nominal_T2p2_Fe0p17": nom_B,
                "alpha_O_strong_range": [min(g["alpha_O_strong"] for g in grid_B), max(g["alpha_O_strong"] for g in grid_B)],
                "alpha_O_weak_range": [min(g["alpha_O_weak"] for g in grid_B), max(g["alpha_O_weak"] for g in grid_B)],
                "reverses_at_nominal": bool(nom_B["alpha_O_strong"] < nom_B["alpha_O_weak"]),
                "reverses_across_all_Tloop": bool(all(g["alpha_O_strong"] < g["alpha_O_weak"] for g in grid_B)),
            },
        }
        if sname == "deconvolved_means":
            mixing_tables[sname]["hypothetical_sensitivity_note"] = (
                "Hypothetical sensitivity scenario derived from the 4x4 nominal-to-perturbed "
                "transition-matrix inversion (legacy key 'deconvolved_means'); assumes both "
                "P(true | nominal) = P(nominal | perturbed) and non-differential misclassification "
                "(within-class mean preservation), neither of which is justified."
            )

    # 2. Sensitivity of alpha_IR^(Fe) to open-flux (Fe/O)_open
    #    Shows explicitly how assigning (Fe/O)_open = 0.0594 attributes all excess to closed loops
    #    by construction, and computes F_open,crit = (Fe/O)_strong / (Fe/O)_open,ref for alpha_IR = 0.
    mfs25 = attr["matched_fs_and_varpart"]["kpvt_rss2.5"]["caliper_matched_fs"]["Fe_O"]
    mfs35 = attr["matched_fs_and_varpart"]["kpvt_rss3.5"]["caliper_matched_fs"]["Fe_O"]
    fe_open_benchmarks = {
        "deep_ch_40tube_med": 0.0556,
        "deep_ch_full_med": 0.0594,
        "near_weak_all_med": round(scenarios["nominal_medians"]["weak"][1], 5),
        "matched_fs_kpvt2p5_weak_med": mfs25["med_b"],
        "slow_only_weak_med": round(scenarios["slow_wind_only_medians"]["weak"][1], 5),
        "near_strong_all_med": round(scenarios["nominal_medians"]["strong"][1], 5),
    }

    fe_open_scan = {}
    for label, fe_open in fe_open_benchmarks.items():
        entry = {"FeO_open": fe_open, "at_FeO_closed_0p17": {}}
        for sname in ["nominal_medians", "polarity_verified_medians", "deconvolved_means", "slow_wind_only_medians"]:
            s_fe = scenarios[sname]["strong"][1]
            w_fe = scenarios[sname]["weak"][1]
            entry["at_FeO_closed_0p17"][sname] = {
                "alpha_Fe_strong": round((s_fe - fe_open) / (0.17 - fe_open), 4),
                "alpha_Fe_weak": round((w_fe - fe_open) / (0.17 - fe_open), 4),
            }
        entry["at_FeO_closed_0p17"]["matched_fs_kpvt2p5"] = {
            "alpha_Fe_strong": round((mfs25["med_a"] - fe_open) / (0.17 - fe_open), 4),
            "alpha_Fe_weak": round((mfs25["med_b"] - fe_open) / (0.17 - fe_open), 4),
        }
        fe_open_scan[label] = entry

    # Incremental closed-loop fraction if open-flux Fe/O equals the matched-f_s weak-field baseline.
    # Note: the 95% CI below divides the median-difference bootstrap CI by the fixed point-estimate
    # denominator (0.17 - Fe/O_weak), i.e. a fixed-denominator plug-in interval.
    matched_fs_incremental = {}
    for k in [
        "kpvt_rss2.5", "kpvt_rss2.5_pol_verified", "kpvt_rss2.5_slow_only",
        "kpvt_rss3.0", "kpvt_rss3.5", "kpvt_rss_opt",
        "mdi_rss2.5", "mdi_rss_opt", "wso_rss2.5",
    ]:
        fe = attr["matched_fs_and_varpart"][k]["caliper_matched_fs"]["Fe_O"]
        denom = 0.17 - fe["med_b"]
        matched_fs_incremental[k] = {
            "FeO_strong": fe["med_a"],
            "FeO_weak_as_open": fe["med_b"],
            "alpha_Fe_excess_nom_0p17": round(fe["diff"] / denom, 4),
            "alpha_Fe_excess_fixed_denom_95ci_nom_0p17": [
                round(fe["diff_95ci"][0] / denom, 4),
                round(fe["diff_95ci"][1] / denom, 4),
            ],
            "F_open_crit_over_weak": round(fe["med_a"] / fe["med_b"], 4),
            "p_mwu": fe["p_mwu"],
        }

    # Also evaluate oxygen-based alpha_IR using H1b (the one ODE scaling calibrated in deep CH: 0.0170 vs 0.0171)
    Tf_h1b_s = invert_freezein_temperature(ode_grp["near_strong"]["O76_H1b_nB_med"])
    Tf_h1b_w = invert_freezein_temperature(ode_grp["near_weak"]["O76_H1b_nB_med"])
    f_h1b_s = oxygen_cie_fractions(Tf_h1b_s)
    f_h1b_w = oxygen_cie_fractions(Tf_h1b_w)
    cf22 = oxygen_cie_fractions(2.2e6)
    caseB_H1b_check = {}
    for sname in ["nominal_medians", "polarity_verified_medians", "deconvolved_means", "slow_wind_only_medians"]:
        so7, sfe = scenarios[sname]["strong"]
        wo7, wfe = scenarios[sname]["weak"]
        ao_s, _ = solve_interchange_mixing_alpha(so7, sfe, f_h1b_s[6], f_h1b_s[7], 0.0594, cf22[6], cf22[7], 0.17)
        ao_w, _ = solve_interchange_mixing_alpha(wo7, wfe, f_h1b_w[6], f_h1b_w[7], 0.0594, cf22[6], cf22[7], 0.17)
        caseB_H1b_check[sname] = {
            "alpha_O_strong_T2p2": round(ao_s, 4),
            "alpha_O_weak_T2p2": round(ao_w, 4),
        }

    incremental_above_weak = {
        "matched_fs_kpvt2p5_strong_vs_weak": {
            "FeO_strong": mfs25["med_a"],
            "FeO_weak_as_open": mfs25["med_b"],
            "alpha_Fe_excess_nom_0p17": round((mfs25["med_a"] - mfs25["med_b"]) / (0.17 - mfs25["med_b"]), 4),
            "alpha_Fe_excess_range_0p15_0p24": [
                round((mfs25["med_a"] - mfs25["med_b"]) / (0.24 - mfs25["med_b"]), 4),
                round((mfs25["med_a"] - mfs25["med_b"]) / (0.15 - mfs25["med_b"]), 4),
            ],
            "F_open_crit_over_weak": round(mfs25["med_a"] / mfs25["med_b"], 4),
        },
        "matched_fs_all_Rss_ge_2p5": matched_fs_incremental,
        "caseB_H1b_deepCH_calibrated_check": caseB_H1b_check,
        "slow_wind_only_strong_vs_weak": {
            "FeO_strong": round(scenarios["slow_wind_only_medians"]["strong"][1], 5),
            "FeO_weak_as_open": round(scenarios["slow_wind_only_medians"]["weak"][1], 5),
            "alpha_Fe_excess_nom_0p17": round(
                (scenarios["slow_wind_only_medians"]["strong"][1] - scenarios["slow_wind_only_medians"]["weak"][1])
                / (0.17 - scenarios["slow_wind_only_medians"]["weak"][1]), 4
            ),
            "F_open_crit_over_weak": round(
                scenarios["slow_wind_only_medians"]["strong"][1] / scenarios["slow_wind_only_medians"]["weak"][1], 4
            ),
        },
        "F_open_crit_over_deep_CH_0p0594": {
            sname: round(scenarios[sname]["strong"][1] / 0.0594, 4)
            for sname in ["nominal_medians", "polarity_verified_medians", "deconvolved_means", "slow_wind_only_medians", "strict_consensus_medians"]
        },
    }

    # 3. Audit of 120-tube ODE calibration in deep coronal holes and near-OCB bins
    ode_audit = {}
    for grp in ["deep_ch", "near_weak", "near_strong"]:
        sub = ode_df[ode_df["group"] == grp]
        obs_m = float(sub["O76_obs"].median())
        rec = {"n": int(len(sub)), "O76_obs_med": round(obs_m, 4)}
        for col, tag in [
            ("O76_H1_geom", "H1_geom"),
            ("O76_H1b_nB", "H1b_nB"),
            ("O76_H2_WSmod", "H2_WSmod"),
            ("O76_H3_condB27", "H3_condB27"),
        ]:
            pred_m = float(sub[col].median())
            rec[tag] = {
                "pred_med": round(pred_m, 4),
                "obs_over_pred": round(obs_m / pred_m, 2),
                "pred_over_obs": round(pred_m / obs_m, 3),
            }
        ode_audit[grp] = rec

    # 4. Complete matched-f_s summary table across all 12 configurations (including KPVT R_ss=3.5)
    #    plus asymptotic (normal-approximation, tie-free) CMH-weighted stratified Mann-Whitney
    #    z-scores and two-sided p-values computed directly from strata counts and Cliff's delta.
    matched_fs_summary = {}
    for k, v in attr["matched_fs_and_varpart"].items():
        cal = v["caliper_matched_fs"]
        cmh = v["cmh_stratified_fs"]
        st = cmh["strata"]
        num_o7 = sum(r["weight"] * r["O76_cliff_d"] for r in st)
        num_fe = sum(r["weight"] * r["FeO_cliff_d"] for r in st)
        var_sum = sum(
            (r["weight"] ** 2) * (r["n_s"] + r["n_w"] + 1.0) / (3.0 * r["n_s"] * r["n_w"])
            for r in st
        )
        z_o7 = num_o7 / math.sqrt(var_sum) if var_sum > 0 else np.nan
        z_fe = num_fe / math.sqrt(var_sum) if var_sum > 0 else np.nan
        p_cmh_o7 = float(2.0 * norm.sf(abs(z_o7))) if np.isfinite(z_o7) else np.nan
        p_cmh_fe = float(2.0 * norm.sf(abs(z_fe))) if np.isfinite(z_fe) else np.nan
        matched_fs_summary[k] = {
            "n_pairs": cal["n_pairs"],
            "fs_med_strong": cal["fs_med_strong"],
            "fs_med_weak": cal["fs_med_weak"],
            "O76_strong_med": cal["O7_O6"]["med_a"],
            "O76_weak_med": cal["O7_O6"]["med_b"],
            "O76_ratio": cal["O7_O6"]["ratio"],
            "O76_95ci": cal["O7_O6"]["ratio_95ci"],
            "O76_cliff_d": cal["O7_O6"]["cliff_d"],
            "O76_p": cal["O7_O6"]["p_mwu"],
            "FeO_strong_med": cal["Fe_O"]["med_a"],
            "FeO_weak_med": cal["Fe_O"]["med_b"],
            "FeO_ratio": cal["Fe_O"]["ratio"],
            "FeO_95ci": cal["Fe_O"]["ratio_95ci"],
            "FeO_cliff_d": cal["Fe_O"]["cliff_d"],
            "FeO_p": cal["Fe_O"]["p_mwu"],
            "C65_ratio": cal["C6_C5"]["ratio"],
            "C65_p": cal["C6_C5"]["p_mwu"],
            "QFe_ratio": cal["Q_Fe"]["ratio"],
            "QFe_p": cal["Q_Fe"]["p_mwu"],
            "va_diff_kms": round(cal["v_alpha"]["diff"], 2),
            "va_p": cal["v_alpha"]["p_mwu"],
            "cmh_O76_ratio": cmh["weighted_O76_ratio"],
            "cmh_O76_cliff_d": cmh["weighted_O76_cliff_d"],
            "cmh_O76_z": round(z_o7, 3),
            "cmh_O76_p": p_cmh_o7,
            "cmh_FeO_ratio": cmh["weighted_FeO_ratio"],
            "cmh_FeO_cliff_d": cmh["weighted_FeO_cliff_d"],
            "cmh_FeO_z": round(z_fe, 3),
            "cmh_FeO_p": p_cmh_fe,
        }
    m120 = lmax_conv["120"]["matched_fs"]
    matched_fs_summary["kpvt_rss2.5_lmax120"] = {
        "n_pairs": m120["caliper_n_pairs"],
        "O76_ratio": m120["caliper_O76_ratio"],
        "O76_p": m120["caliper_O76_p"],
        "FeO_ratio": m120["caliper_FeO_ratio"],
        "FeO_p": m120["caliper_FeO_p"],
        "cmh_O76_cliff_d": m120["cmh_O76_d"],
        "cmh_FeO_cliff_d": m120["cmh_FeO_d"],
    }

    # 5. Diagnostic audit of the hypothetical 4x4 nominal-to-perturbed matrix inversion across all 15 MC members
    deconv_15 = {}
    n_o7_inc = 0
    n_fe_inc = 0
    n_mid_gt_strong_fe = 0
    n_mid_gt_strong_fe_kpvt_mdi = 0
    n_mid_gt_strong_o7 = 0
    for m in ens["ensemble_members"]:
        if "mc" not in m or not m["mc"].get("deconvolution"):
            continue
        dc = m["mc"]["deconvolution"]
        lbl = f"{m['obs']}_rss{m['r_ss']:.1f}"
        o7_inc = dc["deconv_O76_strong_over_weak_gmean"] > dc["obs_O76_strong_over_weak_gmean"]
        fe_inc = dc["deconv_FeO_strong_over_weak_mean"] > dc["obs_FeO_strong_over_weak_mean"]
        mid_gt_s_fe = dc["deconv_mean_FeO"][2] > dc["deconv_mean_FeO"][3]
        mid_gt_s_o7 = dc["deconv_geom_mean_O76"][2] > dc["deconv_geom_mean_O76"][3]
        n_o7_inc += int(o7_inc)
        n_fe_inc += int(fe_inc)
        n_mid_gt_strong_fe += int(mid_gt_s_fe)
        if m["obs"] in ("kpvt", "mdi"):
            n_mid_gt_strong_fe_kpvt_mdi += int(mid_gt_s_fe)
        n_mid_gt_strong_o7 += int(mid_gt_s_o7)
        deconv_15[lbl] = {
            "cond_M": round(dc["cond_M"], 3),
            "O76_obs_gmean_ratio": round(dc["obs_O76_strong_over_weak_gmean"], 4),
            "O76_deconv_gmean_ratio": round(dc["deconv_O76_strong_over_weak_gmean"], 4),
            "O76_increases": bool(o7_inc),
            "FeO_obs_mean_ratio": round(dc["obs_FeO_strong_over_weak_mean"], 4),
            "FeO_deconv_mean_ratio": round(dc["deconv_FeO_strong_over_weak_mean"], 4),
            "FeO_increases": bool(fe_inc),
            "deconv_geom_mean_O76_4bins": [round(x, 5) for x in dc["deconv_geom_mean_O76"]],
            "deconv_mean_FeO_4bins": [round(x, 5) for x in dc["deconv_mean_FeO"]],
            "mid_gt_strong_O76": bool(mid_gt_s_o7),
            "mid_gt_strong_FeO": bool(mid_gt_s_fe),
        }

    payload = {
        "legacy_key_note": (
            "Across all sub-tables in this file ('mixing_tables_complete', 'fe_open_sensitivity_scan', "
            "'incremental_and_critical_open_fip'), the legacy scenario key 'deconvolved_means' denotes "
            "the hypothetical 4x4 nominal-to-perturbed matrix-inversion sensitivity test rather than "
            "established actual back-mapping attenuation."
        ),
        "max_repro_diff_vs_attribution_summary": round(max_verify_diff, 6),
        "mixing_tables_complete": mixing_tables,
        "fe_open_sensitivity_scan": fe_open_scan,
        "incremental_and_critical_open_fip": incremental_above_weak,
        "ode_120tube_calibration_audit": ode_audit,
        "matched_fs_all_12_members": matched_fs_summary,
        "deconvolution_audit_15_members": {
            "methodology_note": (
                "Hypothetical 4x4 matrix-inversion sensitivity test applying the inverse of the "
                "simulated nominal-to-perturbed transition matrix P(nominal | perturbed) (legacy "
                "key 'P_true_given_mapped') to observed nominal class means. Does not establish "
                "actual back-mapping attenuation because neither P(true | nominal) = P(nominal | perturbed) "
                "nor preservation of within-class composition means under misassignment is justified."
            ),
            "n_members": len(deconv_15),
            "n_O76_increases": n_o7_inc,
            "n_FeO_increases": n_fe_inc,
            "n_mid_gt_strong_O76": n_mid_gt_strong_o7,
            "n_mid_gt_strong_FeO": n_mid_gt_strong_fe,
            "n_mid_gt_strong_FeO_kpvt_mdi": n_mid_gt_strong_fe_kpvt_mdi,
            "members": deconv_15,
        },
    }

    out_path = os.path.join(DATA_DIR, "mixing_sensitivity.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)

    print(f"Verified reproduction of attribution_summary.json mixing bounds (max diff = {max_verify_diff:.6f})")
    print(f"Wrote {out_path}")
    print("\n--- Key Sensitivity Highlights ---")
    for sname in ["nominal_medians", "polarity_verified_medians", "deconvolved_means", "slow_wind_only_medians"]:
        mt = mixing_tables[sname]
        ca = mt["CaseA_deepCH_open"]["nominal_T2p2_Fe0p17"]
        cb = mt["CaseB_ODE_H2_open"]["nominal_T2p2_Fe0p17"]
        print(
            f"  {sname:26s}: Fe(0.17) strong={ca['alpha_Fe_strong']:.4f} vs weak={ca['alpha_Fe_weak']:.4f} | "
            f"CaseA O(2.2) strong={ca['alpha_O_strong']:.4f} vs weak={ca['alpha_O_weak']:.4f} | "
            f"CaseB O(2.2) strong={cb['alpha_O_strong']:.4f} vs weak={cb['alpha_O_weak']:.4f}"
        )
    print("\n--- ODE Deep-CH Calibration Shortfall ---")
    dc = ode_audit["deep_ch"]
    print(f"  deep_ch obs={dc['O76_obs_med']}: H1={dc['H1_geom']['pred_med']} ({dc['H1_geom']['obs_over_pred']}x), "
          f"H1b={dc['H1b_nB']['pred_med']} ({dc['H1b_nB']['obs_over_pred']}x), "
          f"H2={dc['H2_WSmod']['pred_med']} ({dc['H2_WSmod']['obs_over_pred']}x short), "
          f"H3={dc['H3_condB27']['pred_med']} ({dc['H3_condB27']['obs_over_pred']}x short)")
    print("\n--- KPVT R_ss=3.5 Matched-f_s ---")
    k35 = matched_fs_summary["kpvt_rss3.5"]
    print(f"  N={k35['n_pairs']}, O76={k35['O76_ratio']}x (95%CI {k35['O76_95ci']}, d={k35['O76_cliff_d']}, p={k35['O76_p']:.4f}), "
          f"FeO={k35['FeO_ratio']}x (95%CI {k35['FeO_95ci']}, d={k35['FeO_cliff_d']}, p={k35['FeO_p']:.4f}), "
          f"CMH O76 d={k35['cmh_O76_cliff_d']}, FeO d={k35['cmh_FeO_cliff_d']}")


if __name__ == "__main__":
    main()
