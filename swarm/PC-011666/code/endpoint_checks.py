#!/usr/bin/env python3
"""Repeat the common-coupling, fixed-bin scale and region checks at endpoints.

The main fits allow signed effective alpha0 values. Separately check the
two-parameter grouping under alpha0 >= 0 with a bound-aware optimizer.
"""
import json
import math

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.stats import chi2

import fit_cty3 as fc
from compare_scales import DATA, FITS, OBS, read, summarize

GROUPS = dict(zip(FITS, (dict(C=0, T=0, y3=0), dict(C=0, T=0, y3=1), dict(C=0, T=1, y3=2))))


def positive_check(ds, theory, mode, fits):
    """Refit the 2-NP model with both alpha0 parameters nonnegative."""
    fm = fc.FastModel(ds, theory, scale_mode=mode)
    is_y = (fm.obs_id == 2).astype(int)

    def residuals(theta):
        pred = fm.predict(theta[0], theta[1:][is_y])
        return solve_triangular(ds["chol"], ds["y"] - pred, lower=True, check_finite=False)

    fits_bound = [
        least_squares(residuals, start, x_scale="jac", bounds=([0.08, 0., 0.], [0.16, 2.5, 2.5]),
                      ftol=1e-12, xtol=1e-12, gtol=1e-12)
        for start in ([0.118, 0.55, 0.55], [0.112, 0.75, 0.05])
    ]
    result = min(fits_bound, key=lambda r: r.cost)
    assert result.success, result.message
    one, two = fits[FITS[0]], fits[FITS[1]]
    assert one["alpha0"][0] > 0  # the restricted one-parameter fit is unchanged
    assert 2*result.cost >= two["chi2"] - 1e-4
    return {
        "n": fm.n,
        "alpha_s": float(result.x[0]), "alpha0": result.x[1:].tolist(),
        "lower_bound_active": (result.active_mask[1:] == -1).tolist(),
        "chi2": float(2 * result.cost),
        "chi2_above_unrestricted_2NP": float(2 * result.cost - two["chi2"]),
        "gain_from_1NP": float(one["chi2"] - 2 * result.cost),
        "delta_alpha_s_from_1NP": float(result.x[0] - one["alpha_s"]),
    }


def main():
    theory = fc.TheoryTable(read("weinzierl_nnlo.json"), read("zeta_and_scale.json"))
    hep = read("hepdata_cty3.json")
    peaks = fc.fit_peak_powerlaws(hep)
    saved = read("fit_results.json")
    edge = saved["scale_var"]["dyn_edge_mu0"]
    primary = fc.select_dataset(hep, theory, peaks)
    out = {"nonnegative_2NP": {}, "endpoint_fixed_bins": {}, "endpoint_regions": {}}

    for mode, fits in (("dyn", saved["primary"]), ("dyn_edge", edge)):
        pos = positive_check(primary, theory, mode, fits)
        out["nonnegative_2NP"][mode] = pos
        print(mode, "nonnegative alpha0", pos)

    # Change the prediction scale, never the membership of the primary set.
    singles = {o: fc.select_dataset(hep, theory, peaks, obs_set=(o,)) for o in OBS}
    specs = {**{o: {o: 0} for o in OBS}, **GROUPS}
    central = {}
    for name, grp in specs.items():
        ds = singles.get(name, primary)
        center = edge[name]
        assert center["n_data"] == ds["n"]
        central[name] = center
        fits = {}
        for factor in (0.5, 1., 2.):
            r = center if factor == 1. else fc.run_fit(
                ds, theory, grp, scale_mode="dyn_edge", scale_fac=factor,
                init_x=[center["alpha_s"], *center["alpha0"]])
            fits[str(factor)] = {k: r[k] for k in ("alpha_s", "alpha0", "chi2", "dof")}
        values = [f["alpha_s"] for f in fits.values()]
        half = (max(values) - min(values)) / 2
        unc = math.hypot(center["alpha_s_err"], half)
        out["endpoint_fixed_bins"][name] = {
            "n": ds["n"], "fits": fits, "sigma_exp": center["alpha_s_err"],
            "scale_shifts": [values[0] - values[1], values[2] - values[1]],
            "half_scale": half, "quad_exp_scale": unc
        }
        print(name, "alpha_s", values, "quadrature", unc)
    out["endpoint_central"] = summarize(central)
    print("Common alpha_s test", out["endpoint_central"]["common_alpha_s"])

    # Separate low- and high-region fits exclude bins straddling the boundary.
    for reg in ("lo", "hi"):
        ds = fc.select_dataset(hep, theory, peaks, region=reg)
        fits = {key: fc.run_region_fit(ds, theory, grp, reg, scale_mode="dyn_edge",
                                       init_x=[edge[key]["alpha_s"], *edge[key]["alpha0"]])
                for key, grp in GROUPS.items()}
        out["endpoint_regions"][reg] = summarize(fits)
        if reg == "hi":
            out["endpoint_regions"][reg]["start_checks"] = {
                key: fits[key]["start_checks"] for key in GROUPS
            }
        print("Endpoint", reg, out["endpoint_regions"][reg])

    # Simultaneous region assignments use all bins. Order the parameters as
    # in fit_cty3: CT_lo, CT_hi, y3_lo, y3_hi for 4-NP, then C,T,y3 by region
    # for 6-NP. Each run includes the unsplit optimum as an initial point.
    assignments = {
        "4NP": {(o, reg): 2 * (o == "y3") + k
                for k, reg in enumerate(("lo", "hi")) for o in OBS},
        "6NP": {(o, reg): 3 * k + i
                for k, reg in enumerate(("lo", "hi")) for i, o in enumerate(OBS)}
    }
    for tag, base in (("4NP", FITS[1]), ("6NP", FITS[2])):
        old = edge[base]
        a0 = old["alpha0"]
        start = np.repeat(a0, 2) if tag == "4NP" else np.tile(a0, 2)
        result = fc.run_fit(primary, theory, assignments[tag], scale_mode="dyn_edge",
                            init_x=[old["alpha_s"], *start])
        row = {k: result[k] for k in ("alpha_s", "alpha_s_err", "alpha0", "chi2", "dof")}
        row["gain"] = old["chi2"] - result["chi2"]
        row["df"] = old["dof"] - result["dof"]
        row["p"] = float(chi2.sf(row["gain"], row["df"]))
        assert row["gain"] >= 0 and row["df"] == len(start) // 2
        out["endpoint_regions"][tag] = row
        print(tag, row)
    (DATA / "endpoint_checks.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
