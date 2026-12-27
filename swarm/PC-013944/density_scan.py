#!/usr/bin/env python3
"""Extend the D0=1 cut above the former density boundary.

All points use the wide radial stencils from the damped n=20 study.
The archived 2.10 and review fields are reused to isolate contour changes.
Uses the Q=0 odd representation tested in test_reduction.py. No maximization
over D0, continuous density, or different layer counts is implied.
"""
import argparse

from review_points import (HERE, G0_PH, EXTRA, contour, field, load, mesh, save)
from reduced_kernel import Kernel

LAYERS = (12, 16, 20)
DENSITIES = [i/100 for i in range(210, 311, 5)]


def stats(fs, k):
    return dict(n_pts=fs["n_pts"], topo=fs["topology"], rho_pair=fs["rho_pair"],
                r_max_found=fs["max_r"], avg_delta_meV=fs["avg_delta_meV"],
                largest_orbit_share=float(6 * fs["wk"].max() / fs["rho_pair"]),
                lam0_by_m={str(m): k.static(m) for m in (1, 0, -1)})


def run_one(n, ne, ref):
    p = (n, 1., ne)
    h = ref[p]["hartree"] if p in ref else field(*p, fold_angles=True)
    r = dict(n=n, D0=1., ne=ne, hartree=h, pair_grid=mesh(n, wide=True))
    if min(h["gap_meV"], h["ef_vb_meV"]) <= 2.:
        return dict(**r, eligible=False)
    fs = contour(h, **r["pair_grid"])
    k = Kernel(fs)
    r.update(eligible=True, **stats(fs, k))
    r["g0"] = {str(m): k.solve(m=m) for m in (1, 0, -1)}
    r["g0_cap280"] = k.solve(cap=280)
    r["g0_full_target"] = k.solve(cap=None)
    r["four_g0_over_n"] = k.solve(g=G0_PH * (4. / n))
    if n == 20:
        r["g0_cap220"] = k.solve(cap=220)
    if p in EXTRA:
        raw = ref[p]
        v = raw["wide"]["g0"] if n != 20 else raw["g0"]["1"]
        assert abs(r["g0"]["1"]["mu_Z"] - v["mu_Z"]) < 1e-6
    return r


def summarize(rows):
    pool = [r for r in rows if r["eligible"]]
    out = {}
    for key in ("g0", "g0_cap280", "g0_full_target", "four_g0_over_n"):
        def value(r):
            return (r[key]["1"] if key == "g0" else r[key])["mu_Z"]
        best = max(pool, key=value)
        out[key] = dict(ne=best["ne"], mu_Z=value(best),
                        endpoint=best["ne"] in (DENSITIES[0], DENSITIES[-1]))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", nargs="+", type=int, choices=LAYERS, default=LAYERS,
                        help="regenerate only these layers, keeping other files")
    args = parser.parse_args()
    d = load("results_review.json")
    ref = {(r["n"], r["D0"], r["ne"]): r for r in d["table"] + d["density"]}
    for n in args.layers:
        rows = []
        for ne in DENSITIES:
            r = run_one(n, ne, ref)
            rows.append(r)
            if r["eligible"]:
                print(n, ne, "lambda0, muZ (+1, 180, 280, target)",
                      *(round(b, 6) for b in (max(r["lam0_by_m"].values()),
                        r["g0"]["1"]["mu_Z"], r["g0_cap280"]["mu_Z"],
                        r["g0_full_target"]["mu_Z"])), flush=True)
            else:
                print(n, ne, "outside the gap filter", flush=True)
            save(f"density_{n}_partial.json", rows)
        summary = summarize(rows)
        print(n, summary, flush=True)
        save(f"density_{n}.json", dict(D0=1., ne_units="1e12 cm^-2", n=n,
             ne_grid=DENSITIES, sampled_highs_m1=summary, rows=rows))
        (HERE / f"density_{n}_partial.json").unlink()


if __name__ == "__main__":
    main()
