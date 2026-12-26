"""Build the revised machine-readable claim from the numerical archives.

The text describes the particular scan in solution.md. Require the stated
maximizer, phases and exclusion decisions before regenerating that text.
"""
import json
from pathlib import Path

import bs_mixing
from verify import (SPEEDS, check_benchmarks, check_scan, check_sensitivity,
                    quartic_witness, read, require)

HERE = Path(__file__).resolve().parent


def make_result(scan, main, mixing, tests):
    rows = check_scan(scan)
    check_benchmarks(main, mixing)
    check_sensitivity(scan, tests)
    peaks = scan["max_abs_YB_ov_obs_by_speed"]
    peak = max(peaks.values(), key=lambda p: p["abs_ratio"])
    winner = rows[peak["pass_id"] - 1]
    require(all(p["grid_id"] == 14 and p["ratio"] < 0 for p in peaks.values()),
            "The maximizing point or sign has changed. Revisit the claim.")
    shift = sum(bs_mixing.shifts(winner["mHp_tree_GeV"], complex(*winner["rho"])))
    witnesses = [quartic_witness(r) for r in rows]
    subsets = {}
    for L in (0, -1, -1.5, -2, -2.5):
        group = [r for r in rows if r["l4"] == L]
        subsets[str(L)] = max(abs(r["YB_ov_obs_vw" + k]) for r in group for k in SPEEDS)

    extended = {
        "criterion": "Compare positive LO top-only charged-Higgs shifts with the approximate boundary discussed in Fig. 5 of arXiv:2509.14708. No new confidence level.",
        "reference": {k: mixing["reference"][k]
                      for k in ("mHp_GeV", "abs_rho_tt", "relative_shift")},
        "data": ["bs_mixing.json", "results_main.json", "washout_check.json"],
    }
    for k in ("BM_A", "BM_B"):
        m, r = mixing[k], main[k]
        extended[k] = {
            "status": "excluded by the cited B_s mixing comparison",
            "mHp_GeV": m["mHp_GeV"], "rho_tt_re_im": m["rho_tt"],
            "DeltaMs_over_SM": m["DeltaMs_over_SM"], "relative_shift": m["relative_shift"],
            "excluded_by_Fig5_comparison": m["excluded_by_Fig5_comparison"],
            "illustrative_DeltaMs_ps_inv": m["illustrative_DeltaMs_ps_inv"],
            "illustrative_YB_final_over_obs": {
                mode: x["YB_final_ov_obs_at_vp"] for mode, x in r["wall_and_transport"].items()},
            "abs_de_3loop_insertion_photon_ecm": abs(r["edms"]["de_3loop_bz"]["de_3loop_gam"]),
            "full_electron_EDM_evaluated": False,
        }
    a, b, c = [peaks[k]["abs_ratio"] for k in SPEEDS]
    sa, sb, sr = [mixing[k]["relative_shift"] for k in ("BM_A", "BM_B", "reference")]
    return {
        "verdict": "partial result",
        "claim": (
            "Of 120 singlet-free conformal two-Higgs-doublet inputs, 23 pass the original "
            "numerical screens. In 69 fixed-speed transport evaluations on the original "
            "interval -30 <= z*Tn <= 50 the maxima of "
            f"|Y_B|/Y_B^obs are {a:.6f}, {b:.6f} and {c:.6f} at v_w = 0.10, 0.30 and 0.55. "
            "All three occur at lambda2 = 0.5, lambda4 = lambda5 = -1, lambda7 = 0, "
            "rho_tt = 0.5 exp(i pi/4) and have negative signed Y_B. These are production "
            "estimates only. Even the sign at v_w = 0.10 is sensitive to the transport interval. "
            "The sample of field directions does not establish boundedness. "
            "In the gauged U(1)_X singlet extension BM-A and BM-B are excluded under the "
            "B_s mixing constraint of arXiv:2509.14708 Fig. 5. Their leading-order shifts "
            f"to Delta M_s are {sa:+.2%} and {sb:+.2%}, versus {sr:+.2%} at the approximate "
            "reference boundary. We retain the thermal histories as excluded illustrations. "
            "Neither a viable example nor a class-wide exclusion is established."),
        "still_open": (
            "An allowed classically conformal model producing the observed final asymmetry "
            "with a completed transition, computed wall speed, CP-violating transport and "
            "post-reheating survival in one history, or an exclusion for a stated class."),
        "YB_obs": scan["YB_obs"],
        "singlet_free": {
            "scan_size": len(scan["edm_grid"]), "n_pass_higgs_jila_bfb": len(rows),
            "n_transport_passing": scan["n_transport_passing"],
            "selection": "kappa_V^2 >= 0.90, positive sampled doublet quartic and lambda2 > 0, |de_BZ| < 4.1e-30 e cm. No mixing cut.",
            "method": "1D S3/T about 140, transverse fields on fixed 1D profile, two-moment WKB at prescribed velocities. No percolation, dynamical velocity, washout or entropy dilution here.",
            "Lw_Tn_range": [min(r["LwT"] for r in rows), max(r["LwT"] for r in rows)],
            "max_abs_YB_ov_obs": peak["abs_ratio"],
            "max_abs_YB_ov_obs_by_speed": peaks,
            "max_abs_YB_ov_obs_by_lambda4_eq_lambda5": subsets,
            "maximizer": {
                "pass_id": winner["pass_id"], "grid_id": winner["grid_id"],
                "lambda2": winner["l2"], "lambda4": winner["l4"], "lambda5": winner["l5"][0],
                "lambda7": winner["l7"][0], "rho_tt_re_im": winner["rho"],
                "abs_de_BZ_over_JILA": winner["de_ov_JILA"],
                "mHp_tree_GeV": winner["mHp_tree_GeV"],
                "LO_DeltaMs_relative_shift_without_filtering": shift,
            },
            "stability_caveat": {
                "test": "Phi2 = i Phi1/500, X1 = 1, same tadpole-adjusted polynomial used in sampled screen",
                "V4_min_among_survivors_on_direction": min(witnesses),
                "V4_max_among_survivors_on_direction": max(witnesses),
                "interpretation": "Sample misses a negative direction. No conclusion on stability of the full loop-corrected potential.",
            },
            "transport_interval_check": {
                "grid_id": tests["grid_id"],
                "Tn_GeV": tests["Tn_GeV"],
                "ratio_at_010_by_case": {c["change"]: c["transport"]["010"]["ratio_obs"]
                                          for c in tests["comparisons"]},
                "interpretation": "One-point sensitivity tests only. The extrema are for the original numerical settings. No interval-independent bound."
            },
            "data": ["nogo_cc_g2hdm.json", "scan.csv", "scan_sensitivity.json"],
        },
        "singlet_extended": extended,
        "closest_prior_result": (
            "The platform lists transition and dilution studies arXiv:2611.16845, "
            "2603.07189 and 2608.16399. arXiv:2509.14708 analyzes CP and EDMs in a "
            "scale-invariant general two-Higgs-doublet model. arXiv:2504.07705 treats "
            "top-driven baryogenesis in an aligned two-Higgs-doublet model. The estimates "
            "here address CP-violating transport as well as the thermal transition."),
        "searches": [
            "https://arxiv.org/html/2509.14708v1#S3.F5", "https://arxiv.org/abs/2007.08141",
            "https://arxiv.org/abs/2402.04224v1", "https://arxiv.org/abs/2411.18639",
            "https://arxiv.org/abs/2212.11841",
        ],
        "verification": (
            "verify.py reconstructs selection and extrema from saved data. The "
            "--recompute-cuts option recalculates the zero-temperature screen. "
            "run_nogo_cc_g2hdm.py reruns the 23 survivors at three speeds. bs_mixing.py "
            "evaluates both box contributions and checks the loop functions by quadrature. "
            "run_all.py reproduces the two thermal illustrations. scan_sensitivity.py "
            "varies the numerical settings at the maximizing input. washout_check.py "
            "checks the direct thermal integrals during cooling."),
        "weakest_step": (
            "The scan uses approximate profiles and imposed velocities. The widths Lw*T "
            "are near two, so the WKB gradient expansion may be unreliable. The extended "
            "examples use a 1D action table and a coupled profile at percolation, with "
            "approximate friction and two-moment transport. The three-loop electron EDM "
            "is incomplete. A full fit would require controlled flavor inputs and "
            "matching corrections beyond the LO comparison."),
    }


if __name__ == "__main__":
    result = make_result(read("nogo_cc_g2hdm.json"), read("results_main.json"),
                         read("bs_mixing.json"), read("scan_sensitivity.json"))
    (HERE / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Regenerated result.json")
