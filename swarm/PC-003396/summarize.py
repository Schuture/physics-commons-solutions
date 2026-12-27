"""Build the revised machine-readable claim from the numerical archives.

The text describes the particular converged scan in solution.md. Require the
stated maximizers, signs, domain convergence and exclusion decisions before
regenerating result.json.
"""
import json
from pathlib import Path

import bs_mixing
from verify import (SPEEDS, check_benchmarks, check_scan, check_sensitivity,
                    quartic_witness, read, require)

HERE = Path(__file__).resolve().parent


def _maximizer_entry(row):
    shift = sum(bs_mixing.shifts(row["mHp_tree_GeV"], complex(*row["rho"])))
    return {
        "pass_id": row["pass_id"],
        "grid_id": row["grid_id"],
        "lambda2": row["l2"],
        "lambda4": row["l4"],
        "lambda5": row["l5"][0],
        "lambda7": row["l7"][0],
        "rho_tt_re_im": row["rho"],
        "abs_de_BZ_over_JILA": row["de_ov_JILA"],
        "mHp_tree_GeV": row["mHp_tree_GeV"],
        "LO_DeltaMs_relative_shift_without_filtering": shift,
    }


def make_result(scan, main, mixing, tests):
    rows = check_scan(scan)
    check_benchmarks(main, mixing)
    check_sensitivity(scan, tests)
    by_gid = {r["grid_id"]: r for r in rows}
    peaks = scan["max_abs_YB_ov_obs_by_speed"]
    peak = max(peaks.values(), key=lambda p: p["abs_ratio"])
    require(peaks["010"]["grid_id"] == 37 and peaks["010"]["ratio"] > 0
            and peaks["030"]["grid_id"] == 14 and peaks["030"]["ratio"] < 0
            and peaks["055"]["grid_id"] == 14 and peaks["055"]["ratio"] < 0,
            "The maximizing points or signs have changed. Revisit the claim.")
    witnesses = [quartic_witness(r) for r in rows]
    subsets = {}
    for L in (0, -1, -1.5, -2, -2.5):
        group = [r for r in rows if r["l4"] == L]
        subsets[str(L)] = max(abs(r["YB_ov_obs_vw" + k]) for r in group for k in SPEEDS)

    conv_summary = {}
    keep_cases = (
        "original_short", "review_50_500", "review_80_500",
        "ext_500_1500", "uniform_500_1500", "production",
        "ext_1500_4000", "asymptotic_bc", "radial_129_fine",
    )
    for gkey in ("grid_14", "grid_37"):
        pt = tests["points"][gkey]
        by_name = {c["change"]: c["transport"] for c in pt["comparisons"]}
        conv_summary[gkey] = {
            "pass_id": pt["pass_id"],
            "grid_id": pt["grid_id"],
            "Tn_GeV": pt["Tn_GeV"],
            "asymptotic_decay_lengths_zT": {
                sp: {k: pt["asymptotic_scales"][sp][k]
                     for k in ("L_sym_max", "L_brk_max", "L_brk_roundtrip_max")}
                for sp in SPEEDS
            },
            "ratio_by_case": {
                cname: {sp: by_name[cname][sp]["ratio_obs"] for sp in SPEEDS}
                for cname in keep_cases
            },
        }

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

    r010 = peaks["010"]["ratio"]
    r030 = peaks["030"]["ratio"]
    r055 = peaks["055"]["ratio"]
    sa, sb, sr = [mixing[k]["relative_shift"] for k in ("BM_A", "BM_B", "reference")]
    return {
        "verdict": "partial result",
        "claim": (
            "Of 120 singlet-free conformal two-Higgs-doublet inputs, 23 pass the original "
            "numerical screens. In 69 fixed-speed transport evaluations on the domain-converged "
            "interval -1000 <= z*Tn <= 3000 (verified to <= 2.7e-8 against exact infinite-domain "
            "asymptotic boundary conditions across all 69 solves), the maxima of |Y_B|/Y_B^obs "
            f"at v_w = 0.10, 0.30 and 0.55 are {abs(r010):.6f} (signed {r010:+.6f}, grid 37: "
            "lambda2 = 0.5, lambda4 = lambda5 = -2, lambda7 = 0, rho_tt = 0.2 exp(i pi/4)), "
            f"{abs(r030):.6f} (signed {r030:+.6f}, grid 14: lambda2 = 0.5, lambda4 = lambda5 = -1, "
            f"lambda7 = 0, rho_tt = 0.5 exp(i pi/4)), and {abs(r055):.6f} (signed {r055:+.6f}, "
            f"grid 14), with overall maximum {peak['abs_ratio']:.6f} at v_w = 0.30. "
            "These are production estimates at prescribed speeds without percolation, computed "
            "wall speeds, reheating, dilution or washout; the sampled positivity screen misses "
            "a negative quartic direction and does not establish physical vacuum stability. "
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
            "scan_size": len(scan["edm_grid"]),
            "n_pass_higgs_jila_bfb": len(rows),
            "n_transport_passing": scan["n_transport_passing"],
            "selection": "kappa_V^2 >= 0.90, positive sampled doublet quartic and lambda2 > 0, |de_BZ| < 4.1e-30 e cm. No mixing cut.",
            "method": (
                "1D S3/T about 140, transverse fields on fixed 1D profile, two-moment WKB at "
                "prescribed velocities on -1000 <= z*Tn <= 3000 (uniform dz*Tn = 0.125 across "
                "[-20, 30] with smoothly stretched geometric tails, tol = 1e-6). No percolation, "
                "dynamical velocity, washout or entropy dilution here."),
            "transport_settings": scan["transport_settings"],
            "Lw_Tn_range": [min(r["LwT"] for r in rows), max(r["LwT"] for r in rows)],
            "max_abs_YB_ov_obs": peak["abs_ratio"],
            "max_abs_YB_ov_obs_by_speed": peaks,
            "max_abs_YB_ov_obs_by_lambda4_eq_lambda5": subsets,
            "maximizers": {
                "overall_and_vw030_vw055": _maximizer_entry(by_gid[14]),
                "vw010": _maximizer_entry(by_gid[37]),
            },
            "stability_caveat": {
                "test": "Phi2 = i Phi1/500, X1 = 1, same tadpole-adjusted polynomial used in sampled screen",
                "V4_min_among_survivors_on_direction": min(witnesses),
                "V4_max_among_survivors_on_direction": max(witnesses),
                "interpretation": "Sample misses a negative direction. No conclusion on stability of the full loop-corrected potential.",
            },
            "transport_convergence_check": conv_summary,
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
            "verify.py reconstructs selection, converged extrema, asymptotic-BC agreement "
            "and sensitivity checks from saved data. The --recompute-cuts option recalculates "
            "the zero-temperature screen. run_nogo_cc_g2hdm.py reruns all 23 survivors on "
            "[-1000, 3000] and checks every solve against exact asymptotic BCs. "
            "scan_sensitivity.py checks domain, uniform-grid, tolerance, wall-mesh and radial "
            "convergence at grids 14 and 37. bs_mixing.py evaluates both box contributions "
            "and checks the loop functions by quadrature. run_all.py reproduces the two "
            "thermal illustrations. washout_check.py checks the direct thermal integrals during cooling."),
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
