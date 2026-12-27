#!/usr/bin/env python3
"""Reconstruct the scale comparisons from saved fits, optionally refit the key rows.

The default command only needs Python. --refit uses the three input tables,
SciPy least squares with Cholesky-whitened residuals, and the shipped model.
The optimizer and quadratic form differ from those used by run_fit().
"""
import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OBS = ("C", "T", "y3")
FITS = ("CTy3_1NP", "CTy3_2NP_CT_y3", "CTy3_3NP")
# Source of the two external reference values: 2501.18173, Table 5.
E_REFERENCE = 0.1181
STD_REFERENCE = 0.1173


def read(name):
    return json.loads((DATA / name).read_text())


def compare(a, b, c):
    """Use full precision in differences. 1->2 and 2->3 each add one parameter."""
    gain = a["chi2"] - b["chi2"]
    return {
        "chi2": [r["chi2"] for r in (a, b, c)],
        "alpha_s": [r["alpha_s"] for r in (a, b, c)],
        "alpha0": [r["alpha0"] for r in (a, b, c)],
        "gain_1_to_2": gain,
        "p_1_to_2": math.erfc(math.sqrt(gain / 2)),
        "delta_alpha_s_1_to_2": b["alpha_s"] - a["alpha_s"],
        "gain_2_to_3": b["chi2"] - c["chi2"],
        "delta_alpha_s_1_to_3": c["alpha_s"] - a["alpha_s"],
        "alpha0_y3_minus_CT": b["alpha0"][1] - b["alpha0"][0],
    }


def summarize(block):
    a, b, c = [block[name] for name in FITS]
    out = compare(a, b, c)
    out.update({
        "n": a["n_data"],
        "dof": [r["dof"] for r in (a, b, c)],
        "chi2_per_dof": [r["chi2_dof"] for r in (a, b, c)],
        "sigma_exp": [r["alpha_s_err"] for r in (a, b, c)],
        "offset_from_E": [r["alpha_s"] - E_REFERENCE for r in (a, b, c)],
        "offset_from_std": [r["alpha_s"] - STD_REFERENCE for r in (a, b, c)],
        "gain_by_observable": {
            o: a["per_obs_chi2"][o]["chi2"] - b["per_obs_chi2"][o]["chi2"] for o in OBS
        },
    })
    assert out["dof"] == [out["n"] - p for p in (2, 3, 4)]
    for r in (a, b, c):
        assert r["n_data"] == out["n"]
        assert math.isclose(sum(r["per_obs_chi2"][o]["chi2"] for o in OBS), r["chi2"], abs_tol=1e-8)
    assert math.isclose(sum(out["gain_by_observable"].values()), out["gain_1_to_2"], abs_tol=1e-8)
    if all(o in block for o in OBS):
        # Independent observable blocks, two common-alpha_s constraints.
        assert sum(block[o]["n_data"] for o in OBS) == out["n"]
        assert c["dof"] - sum(block[o]["dof"] for o in OBS) == 2
        difference = c["chi2"] - sum(block[o]["chi2"] for o in OBS)
        out["common_alpha_s"] = {
            "individual_alpha_s": {o: block[o]["alpha_s"] for o in OBS},
            "gain_3_to_independent": difference, "df": 2, "p": math.exp(-difference / 2),
        }
    return out


def comparisons():
    results = read("fit_results.json")
    scan = read("crossing_scan.json")["scan"]
    n = results["primary"][FITS[0]]["n_data"]
    fixed = []
    for s in scan:
        rows = [
            {"chi2": s["chi2_1NP"], "alpha_s": s["as_1NP"], "alpha0": [s["a0_1NP"]]},
            {"chi2": s["chi2_2NP"], "alpha_s": s["as_2NP"], "alpha0": [s["a0_CT"], s["a0_y3"]]},
            {"chi2": s["chi2_3NP"], "alpha_s": s["as_3NP"], "alpha0": [s["a0_C"], s["a0_T"], s["a0_y3_3"]]},
        ]
        row = compare(*rows)
        assert math.isclose(row["gain_1_to_2"], s["dchi2_12"], abs_tol=1e-8)
        assert math.isclose(row["gain_2_to_3"], s["dchi2_23"], abs_tol=1e-8)
        fixed.append({"xR": s["xR"], "n": n, **row})
    crossings = []
    for u, v in zip(fixed, fixed[1:]):
        a, b = u["alpha0_y3_minus_CT"], v["alpha0_y3_minus_CT"]
        if a * b < 0:
            crossings.append(u["xR"] - a * (v["xR"] - u["xR"]) / (b - a))
    return {
        "order": ["1-NP", "2-NP CT and y3", "3-NP C, T and y3"],
        "reference_alpha_s": {"E": E_REFERENCE, "standard": STD_REFERENCE},
        "midpoint": summarize(results["primary"]),
        "endpoints": summarize(results["scale_var"]["dyn_edge_mu0"]),
        "Q_over_2": summarize(results["scale_var"]["fixed_Q_x0.5"]),
        "fixed": fixed, "linear_crossings": crossings,
        "midpoint_regions": {
            reg: summarize(results["range_and_region"]["region_" + reg]) for reg in ("lo", "hi")
        },
    }


def show(label, row):
    a, b = row["alpha_s"][:2]
    x, y = row["chi2"][:2]
    n = row["n"]
    print(f"{label:12}  {a:.5f} -> {b:.5f}   {x/(n-2):.3f} -> {y/(n-3):.3f}  "
          f"{row['gain_1_to_2']:8.2f}  {row['delta_alpha_s_1_to_2']:+.5f}  "
          f"{row['p_1_to_2']:.4g}")


def refit(summary):
    """Check actual scale arrays, predictions and independent minimizations."""
    import numpy as np
    from scipy.linalg import solve_triangular
    from scipy.optimize import least_squares
    import fit_cty3 as fc

    th = fc.TheoryTable(read("weinzierl_nnlo.json"), read("zeta_and_scale.json"))
    hep = read("hepdata_cty3.json")
    peaks = fc.fit_peak_powerlaws(hep)
    ds = fc.select_dataset(hep, th, peaks)
    ds_edge = fc.select_dataset(hep, th, peaks, scale_mode="dyn_edge")
    assert ds_edge["items"] == ds["items"]
    np.testing.assert_array_equal(ds_edge["V"], ds["V"])
    assert ds["n"] == 853
    # Example in Section 2.1. Select by measurement, never by array position.
    sample, = [i for i, b in enumerate(ds["items"])
               if b["obs"] == "y3" and b["exp"] == "ALEPH"
               and b["Q"] == 91.2 and (b["lo"], b["hi"]) == (-4.2, -4.)]
    settings = [("dyn", 1., summary["midpoint"]), ("dyn_edge", 1., summary["endpoints"])]
    settings.extend(("fixed", r["xR"], r) for r in summary["fixed"])
    assert [r["xR"] for r in summary["fixed"]] == [
        0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.75, 1.00, 1.50, 2.00
    ]
    max_diff = np.zeros(3)
    for mode, factor, target in settings:
        fm = fc.FastModel(ds, th, scale_mode=mode, scale_fac=factor)
        assert fm.n == target["n"]
        # The histogram is in ln(y3). First invert each edge, then average
        # the resulting linear values only in the midpoint prescription.
        for obs, ii in zip(OBS, fm.idx_obs):
            lo = np.exp(fm.lo[ii]) if obs == "y3" else fm.lo[ii]
            hi = np.exp(fm.hi[ii]) if obs == "y3" else fm.hi[ii]
            for v, mu in ((lo, fm.muR_lo[ii]), (hi, fm.muR_hi[ii])):
                arg = (lo + hi) / 2 if mode == "dyn" else v
                expected = factor * fm.Q[ii]
                if mode != "fixed":
                    expected *= th.mu0_over_Q(obs, arg)
                np.testing.assert_allclose(mu, expected, rtol=2e-14, atol=1e-13)
        if mode == "dyn_edge":
            assert np.all(fm.muR_hi > fm.muR_lo)
        else:
            np.testing.assert_array_equal(fm.muR_hi, fm.muR_lo)
        if mode != "fixed":
            print(f"{mode}  ALEPH y3 at 91.2 GeV, log bin [-4.2, -4.0]: "
                  f"mu_-={fm.muR_lo[sample]:.5f}, mu_+={fm.muR_hi[sample]:.5f} GeV")
        if mode == "dyn":
            ratio = fm.muR_lo / fm.Q
            print(f"Midpoint mu0/Q range [{min(ratio):.5f}, {max(ratio):.5f}], "
                  f"{np.count_nonzero(ratio > 0.25)} of {fm.n} above 1/4")
        print(f"Refitting {mode} x {factor:g} on {fm.n} bins")
        for j, labels in enumerate(((0, 0, 0), (0, 0, 1), (0, 1, 2))):
            gid = np.array(labels)[fm.obs_id]

            def whitened(x):
                r = fm.y - fm.predict(x[0], x[1:][gid])
                return solve_triangular(ds["chol"], r, lower=True, check_finite=False)

            # Start independently of the posted fit. Use a second start with
            # a smaller effective y3 parameter when it is fitted separately.
            starts = [[0.118] + [0.55] * (j + 1)]
            if j:
                starts.append([0.113] + [0.72] * j + [0.03])
            optima = [
                least_squares(whitened, x0, bounds=([0.08] + [-1.]*(j+1), [0.16] + [2.5]*(j+1)),
                              x_scale="jac", ftol=1e-12, xtol=1e-12, gtol=1e-12)
                for x0 in starts
            ]
            fit = min(optima, key=lambda r: r.cost)
            assert fit.success, fit.message
            ref = np.array([target["alpha_s"][j], *target["alpha0"][j]])
            # run_fit uses Nelder-Mead and Powell with finite tolerances.
            np.testing.assert_allclose(fit.x[0], ref[0], atol=3e-7, rtol=0)
            np.testing.assert_allclose(fit.x[1:], ref[1:], atol=3e-5, rtol=0)
            np.testing.assert_allclose(2*fit.cost, target["chi2"][j], atol=2e-4, rtol=0)
            max_diff = np.maximum(max_diff, [abs(fit.x[0] - ref[0]),
                                             max(abs(fit.x[1:] - ref[1:])),
                                             abs(2*fit.cost - target["chi2"][j])])
            print(f"  {j+1}-NP   alpha_s {fit.x[0]:.8f}   chi2 {2*fit.cost:.6f}")

            # Compare all bins to the pointwise implementation at the saved
            # 2-NP fit. This also checks the subtraction and recoil scales.
            # The two paths use 16 and 12 RK4 steps respectively.
            if j == 1:
                fast = fm.predict(ref[0], ref[1:][gid])
                direct = np.empty_like(fast)
                for obs, ii in zip(OBS, fm.idx_obs):
                    direct[ii] = th.predict_bins(obs, fm.lo[ii], fm.hi[ii], fm.Q[ii],
                                                 ref[0], ref[1:][gid[ii]], mode, factor)
                err = np.max(np.abs((direct - fast) / np.sqrt(ds["V"].diagonal())))
                print(f"  Max |direct - vectorized| / experimental bin error = {err:.3g}")
                assert err < 1e-5
    print("Max abs refit differences in alpha_s, alpha0, chi2:", max_diff)
    print("All scale, bin, prediction and refit checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true", help="check both dynamical and all fixed scales from the input tables")
    parser.add_argument("--write", action="store_true", help="write data/scale_comparison.json")
    args = parser.parse_args()
    summary = comparisons()
    print("Scale          alpha_s (1 to 2)     chi2/dof (1 to 2)   gain    shift    nominal p")
    for label in ("midpoint", "endpoints"):
        show(label, summary[label])
    for r in summary["fixed"]:
        show(f"{r['xR']:.2f} Q", r)
    for region, r in summary["midpoint_regions"].items():
        show("midpoint " + region, r)
    print("Linear interpolation of alpha0_y3 - alpha0_CT, zero at x_R =", summary["linear_crossings"])
    if args.refit:
        refit(summary)
    if args.write:
        (DATA / "scale_comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
