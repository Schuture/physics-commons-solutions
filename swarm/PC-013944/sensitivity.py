#!/usr/bin/env python3
"""Separate effects of the Matsubara sum, Fermi-contour mesh and Hartree field.

Inputs are the saved direct-solver states in results_review.json. The pole
weights can vary strongly even for small field changes. These are sensitivity
tests, not a convergence extrapolation.
"""
from review_points import TEMPS, contour, crossing, field, load, save
from reduced_kernel import Kernel
from density_scan import stats


def temperature_check(k, cutoff, temps):
    points = [k.solve(T=t, cap=None, cutoff=cutoff) for t in temps]
    bracket = crossing(points)
    while bracket and bracket["hi_K"] - bracket["lo_K"] > .005:
        mid = .5 * (bracket["lo_K"] + bracket["hi_K"])
        points.append(k.solve(T=mid, cap=None, cutoff=cutoff))
        bracket = crossing(points)
    return dict(target=cutoff, points=sorted(points, key=lambda p: p["T_K"]),
                crossing=bracket)


def frequency(r):
    fs = contour(r["hartree"], **r["pair_grid"])
    k = Kernel(fs)
    out = dict(n=r["n"], D0=r["D0"], ne=r["ne"], role=r["role"])
    cap180 = r["g0"]["1"]
    cap280 = next(p for p in r["temperatures"] if p["T_K"] == .1)
    out["caps"] = [cap180, cap280]
    targets = [5.5]
    if r["n"] in (6, 8, 9, 12) or r["role"] == "density":
        targets += [8., 11.]
    out["uncapped"] = [k.solve(cap=None, cutoff=x) for x in targets]
    print("cutoff", r["n"], r["ne"], [round(p["mu_Z"], 6)
          for p in out["caps"] + out["uncapped"]], flush=True)
    if r["n"] in (8, 9):
        out["temperature_checks"] = [temperature_check(k, x, (.5, 1., 2.))
                                     for x in targets]
    if r["n"] == 6 or (r["n"] == 12 and r["role"] == "density"):
        out["low_T_check"] = [k.solve(T=t, cap=None) for t in (.05, .2)]
    return out


def evaluate(h, cfg, tag):
    fs = contour(h, **cfg)
    k = Kernel(fs)
    r = dict(tag=tag, n=h["n"], D0=h["D0"], ne=h["ne"],
             hartree=h, pair_grid=cfg, **stats(fs, k))
    r["cap180"] = k.solve()
    if h["n"] in (8, 9):
        r["at_one_K"] = k.solve(T=1., cap=None)
    print("mesh", tag, h["n"], h["ne"], cfg["n_th"], cfg["n_r"], h["grid"],
          "rho, lambda, muZ", round(fs["rho_pair"], 4),
          round(max(r["lam0_by_m"].values()), 5), round(r["cap180"]["mu_Z"], 5),
          flush=True)
    return r


def spatial(r):
    n, d, ne = (r[key] for key in ("n", "D0", "ne"))
    h, cfg = r["hartree"], r["pair_grid"]
    rows = [evaluate(h, cfg, "reference")]
    # Hold potential, chemical potential and radial endpoints fixed.
    grids = [(72, 519), (144, 260), (144, 519)]
    if n == 9:
        grids += [(72, 1037), (108, 260), (216, 260)]
    for nt, nr in grids:
        rows.append(evaluate(h, dict(cfg, n_th=nt, n_r=nr), "contour"))
    # Keep the original contour settings in all Hartree comparisons.
    for grid in [(28, 10, 8), (44, 16, 12), (56, 20, 16)]:
        h2 = field(n, d, ne, grid=grid, tol=1.e-7)
        rows.append(evaluate(h2, cfg, "Hartree"))
    if n == 9:
        for x in (1.74, 1.76):
            rows.append(evaluate(field(n, d, x), cfg, "density"))
    return rows


def old_followup(r):
    # The original follow-up omitted mix=0.30 and therefore used the
    # Anderson default 0.25. Compare with identical frequency settings.
    h = field(r["n"], r["D0"], r["ne"], mix=.25)
    fs = contour(h, **r["pair_grid"])
    k = Kernel(fs)
    vals = [k.solve(T=t, cap=280) for t in TEMPS]
    info = dict(n=r["n"], D0=r["D0"], ne=r["ne"], hartree=h,
                lam0=k.static(), cap180=k.solve(), temperatures=vals,
                coarse_crossing=crossing(vals))
    print("old mix", h["n"], info["lam0"], info["cap180"]["mu_Z"],
          info["coarse_crossing"], flush=True)
    return info


def main():
    data = load("results_review.json")
    out = dict(frequency=[], spatial=[])
    for r in data["table"] + data["density"] + [data["audit"]]:
        out["frequency"].append(frequency(r))
    for r in [next(x for x in data["table"] if x["n"] == n) for n in (9, 8)] + [
            data["audit"], data["density"][0]]:
        out["spatial"].extend(spatial(r))
    out["followup_mix"] = [old_followup(r) for r in data["table"]
                           if r["n"] in (5, 6, 7, 8, 9)]
    save("results_sensitivity.json", out)


if __name__ == "__main__":
    main()
